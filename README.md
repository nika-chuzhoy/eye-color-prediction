# eye-color-prediction

This code trains various models for predicting eye color from public genotype data from the Harvard Personal Genome Project.

## Running the code
The main functionality is in `analyze_genotypes.ipynb`. All the necessary data to run the notebook is already in `genotypes.csv`. However, if you want to recreate the dataset, run ``uv sync``, ``uv run python download_pgp_data.py``. This will download the data directly from the Havard PGP website.