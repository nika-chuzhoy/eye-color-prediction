#!/usr/bin/env python3
"""Download PGP genotype files and write extractable IrisPlex SNPs to CSV."""

import argparse
import csv
import html
import io
import re
import zipfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import unquote, urljoin, urlparse
from urllib.request import Request, urlopen

BASE_DIR = Path(__file__).resolve().parent
PGP_PUBLIC_DATA_URL = "https://my.pgp-hms.org/public_genetic_data"
CSV_PATH = BASE_DIR / "PGPBasicPhenotypesSurvey2015.csv"
OUTPUT_CSV = BASE_DIR / "genotypes.csv"
TIMEOUT = 90
MAX_WORKERS = 64
UA = "Mozilla/5.0 (X11; Linux x86_64) PGP-IrisPlex-downloader/1.0"
LINK_RE = re.compile(r'<a\s[^>]*href="([^"]*)"[^>]*>(.*?)</a>', re.I | re.S)
TAG_RE = re.compile(r"<[^>]+>")
TARGET_SNPS = [
    "rs12913832",
    "rs1800407",
    "rs12896399",
    "rs16891982",
    "rs1393350",
    "rs12203592",
]
TARGET_SNP_SET = set(TARGET_SNPS)
OUTPUT_COLUMNS = ["participant_id", "eye_color_rating", *TARGET_SNPS]
PARTICIPANT_ID_RE = re.compile(r"(hu[0-9A-Za-z]+)")
COMPLEMENT = str.maketrans({"A": "T", "T": "A", "C": "G", "G": "C"})


def fetch(url):
    # Open a URL with user-agent and timeout
    return urlopen(Request(url, headers={"User-Agent": UA}), timeout=TIMEOUT)


def extract_links(page_html):
    # Return list of (href, visible_text) from all <a> tags
    return [
        (html.unescape(href), TAG_RE.sub("", html.unescape(text)).strip())
        for href, text in LINK_RE.findall(page_html)
    ]


def guess_filename(url, headers=None):
    # Extract filename from content-disposition header or URL path
    if headers:
        cd = headers.get("content-disposition", "")
        m = re.search(r"filename\*=UTF-8''([^;]+)", cd, re.I) or re.search(r'filename="?([^";]+)"?', cd, re.I)
        if m:
            return unquote(m.group(1).strip('"'))
    return Path(unquote(urlparse(url).path)).name or "download.bin"


def normalize_participant_id(text):
    match = PARTICIPANT_ID_RE.search(text)
    return match.group(1) if match else None


def load_eye_ratings():
    # Read participant eye-color ratings used in the output CSV
    ratings = {}
    with CSV_PATH.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            return ratings
        eye_column = next(
            name
            for name in reader.fieldnames
            if "left eye" in name.lower() and "photograph number" in name.lower()
        )
        for row in reader:
            participant_id = normalize_participant_id(row.get("Participant", ""))
            eye_color_rating = (row.get(eye_column) or "").strip()
            if participant_id and eye_color_rating and participant_id not in ratings:
                ratings[participant_id] = eye_color_rating
    return ratings


def find_download_url(row_html):
    # Find the download link inside a single HTML table row
    for href, text in extract_links(row_html):
        if text.lower() == "download" or "/user_file/download/" in href.lower() or "genome_download.php" in href.lower():
            return urljoin(PGP_PUBLIC_DATA_URL, href)
    return None


def parse_public_genetic_entries(page_html, pid_set):
    # Scan the full page for download links belonging to participants
    entries = defaultdict(list)
    seen = set()
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", page_html, re.I | re.S):
        m = re.search(r"\bhu[0-9A-Za-z]{6,8}\b", row)
        if not m or m.group(0) not in pid_set:
            continue
        pid = m.group(0)
        url = find_download_url(row)
        if url and (pid, url) not in seen:
            seen.add((pid, url))
            entries[pid].append(url)
    return entries


def resolve_download_targets(entry_url):
    # Follow a download link and find actual .zip/.txt file URLs
    with fetch(entry_url) as resp:
        final_url = resp.geturl()
        headers = {k.lower(): v for k, v in resp.headers.items()}
        if "text/html" not in headers.get("content-type", "").lower():
            return [(final_url, guess_filename(final_url, headers))]
        html = resp.read().decode("utf-8", errors="ignore")

    candidates = []
    seen = set()
    for href, text in extract_links(html):
        url = href if href.startswith(("http://", "https://")) else urljoin(final_url, href)
        if url in seen or href.startswith("#"):
            continue
        name = guess_filename(url)
        low = (url + name).lower()
        if any(tok in low for tok in (".zip", ".txt", "/download/")):
            seen.add(url)
            candidates.append((url, name))

    rank = lambda item: (2 if item[1].lower().endswith(".zip") else 1 if item[1].lower().endswith(".txt") else 0)
    candidates.sort(key=rank, reverse=True)
    return candidates


def normalize_genotype(genotype):
    genotype = (genotype or "").strip().upper()
    if not genotype or genotype in {"--", "00", "NA"}:
        return "NA"
    letters = [base for base in genotype if base in "ACGT"]
    if not letters:
        return "NA"
    return "".join(letters)


def flip_genotype(genotype):
    if genotype == "NA":
        return genotype
    flipped = genotype.translate(COMPLEMENT)
    return "".join(sorted(flipped))


def read_target_snps(handle):
    # Extract TARGET_SNPS from a text stream; return None if none are present
    genotypes = {snp: "NA" for snp in TARGET_SNPS}
    found_any = False
    remaining = set(TARGET_SNPS)
    for line in handle:
        if not line or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 4:
            continue
        rsid = fields[0]
        if rsid in TARGET_SNP_SET:
            genotypes[rsid] = normalize_genotype(fields[3])
            found_any = True
            remaining.discard(rsid)
            if not remaining:
                break
    return genotypes if found_any else None


def should_flip(genotypes):
    rs12913832 = genotypes["rs12913832"]
    alleles = set(rs12913832)
    if not alleles:
        return False
    if alleles <= {"A", "G"}:
        return False
    if alleles <= {"C", "T"}:
        return True
    return False


def process_download(pid, eye_color_rating, url, file_name):
    # Download a file into memory, unzip if needed, and extract TARGET_SNPS from txt files
    actions = []
    rows = []
    with fetch(url) as resp:
        payload = resp.read()

    suffix = Path(file_name or "").suffix.lower()
    if suffix == ".zip":
        try:
            with zipfile.ZipFile(io.BytesIO(payload)) as zf:
                for info in zf.infolist():
                    if info.is_dir() or not Path(info.filename).name:
                        continue
                    name = Path(info.filename).name
                    if Path(name).suffix.lower() != ".txt":
                        actions.append(("skipped", f"{name} (not txt)"))
                        continue
                    with zf.open(info) as raw_handle:
                        with io.TextIOWrapper(raw_handle, encoding="utf-8", errors="ignore") as text_handle:
                            genotypes = read_target_snps(text_handle)
                    if not genotypes:
                        actions.append(("skipped", f"{name} (no target SNPs found)"))
                        continue
                    flipped = False
                    if should_flip(genotypes):
                        genotypes = {snp: flip_genotype(genotype) for snp, genotype in genotypes.items()}
                        flipped = True
                    rows.append(
                        (
                            {
                                "participant_id": pid,
                                "eye_color_rating": eye_color_rating,
                                **genotypes,
                            },
                            flipped,
                            name,
                        )
                    )
                    actions.append(("ready", name))
        except zipfile.BadZipFile:
            return [("skipped", f"{file_name} (invalid zip)")], rows
        return actions, rows

    if suffix != ".txt":
        return [("skipped", f"{file_name} (not txt)")], rows

    with io.TextIOWrapper(io.BytesIO(payload), encoding="utf-8", errors="ignore") as handle:
        genotypes = read_target_snps(handle)
    if not genotypes:
        return [("skipped", f"{file_name} (no target SNPs found)")], rows

    flipped = False
    if should_flip(genotypes):
        genotypes = {snp: flip_genotype(genotype) for snp, genotype in genotypes.items()}
        flipped = True
    rows.append(
        (
            {
                "participant_id": pid,
                "eye_color_rating": eye_color_rating,
                **genotypes,
            },
            flipped,
            file_name,
        )
    )
    actions.append(("ready", file_name))
    return actions, rows


def process_entry(pid, eye_color_rating, entry_url):
    # Resolve one participant link and process each downloadable target
    events = []
    rows = []
    try:
        targets = resolve_download_targets(entry_url)
    except Exception as e:
        return [("error", f"{pid}: resolve error: {e}")], rows

    if not targets:
        return [("info", f"{pid}: no downloadable targets found for {entry_url}")], rows

    for file_url, file_name in targets:
        events.append(("info", f"{pid}: downloading {file_name or file_url}"))
        try:
            actions, new_rows = process_download(pid, eye_color_rating, file_url, file_name)
        except Exception as e:
            events.append(("error", f"{pid}: download error: {e}"))
            continue
        rows.extend(new_rows)
        for action, detail in actions:
            events.append((action, f"{pid} {action} {detail}"))
    return events, rows


def parse_args():
    parser = argparse.ArgumentParser(
        description="Download PGP genotype files and write extractable IrisPlex SNPs to CSV."
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help='silence per-file progress logs',
    )
    return parser.parse_args()


def main():
    # Read phenotypes, scrape PGP page, and stream extracted rows to CSV
    args = parse_args()

    if not CSV_PATH.exists():
        print(f"Missing CSV: {CSV_PATH}")
        return 1

    eye_ratings = load_eye_ratings()
    if not eye_ratings:
        print("No participant eye ratings found.")
        return 1
    pids = sorted(eye_ratings)

    with fetch(PGP_PUBLIC_DATA_URL) as resp:
        page = resp.read().decode("utf-8", errors="ignore")

    entries = parse_public_genetic_entries(page, set(pids))
    matched = [p for p in pids if entries.get(p)]
    print(f"Participants in CSV: {len(pids)}, with downloads: {len(matched)}")

    wrote = skipped = errors = 0
    flipped_count = 0
    skipped_duplicate_files = 0
    seen_participants = set()
    jobs = [(pid, entry_url) for pid in matched for entry_url in entries[pid]]

    if not args.quiet:
        for pid in matched:
            print(f"{pid}: checking {len(entries[pid])} link(s)")

    with OUTPUT_CSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS)
        writer.writeheader()
        handle.flush()

        with ThreadPoolExecutor(max_workers=min(MAX_WORKERS, max(1, len(jobs)))) as executor:
            futures = [
                executor.submit(process_entry, pid, eye_ratings[pid], entry_url)
                for pid, entry_url in jobs
            ]
            for future in as_completed(futures):
                events, rows = future.result()
                for action, detail in events:
                    if action == "info":
                        if not args.quiet:
                            print(f"  info: {detail}")
                        continue
                    if action == "error":
                        errors += 1
                        print(detail)
                        continue
                    if action == "skipped":
                        skipped += 1
                        if not args.quiet:
                            print(f"  skipped: {detail} (wrote={wrote} skipped={skipped} err={errors})")
                        continue
                    if not args.quiet:
                        print(f"  ready: {detail}")

                for row, flipped, source_name in rows:
                    participant_id = row["participant_id"]
                    if participant_id in seen_participants:
                        skipped += 1
                        skipped_duplicate_files += 1
                        if not args.quiet:
                            print(
                                f"  skipped: {participant_id} duplicate result from {source_name} "
                                f"(wrote={wrote} skipped={skipped} err={errors})"
                            )
                        continue
                    writer.writerow(row)
                    handle.flush()
                    seen_participants.add(participant_id)
                    wrote += 1
                    if flipped:
                        flipped_count += 1
                    if not args.quiet:
                        print(
                            f"  wrote: {participant_id} from {source_name} "
                            f"(rows={wrote} skipped={skipped} err={errors})"
                        )

    print(f"Done: rows={wrote} skipped={skipped} errors={errors}")
    print(f"Flipped strands: {flipped_count}")
    print(f"Skipped duplicate participant files: {skipped_duplicate_files}")
    print(f"Output: {OUTPUT_CSV.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
