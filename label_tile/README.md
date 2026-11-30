# label_tile: footprint-level disturbance labels

1. Build the layer index once on the Hub (TMF v1.2025 from Source Cooperative, GFC from Veronika's copy):
   `python label_tile/build_index.py --out label_tile/disturbance_index.json --check`
2. Brazil on the Hub (no DPS needed):
   `python label_tile/run_local.py --matches <BRA RDS> --iso3 BRA --shots-dir <drift-v1 outputs> --out /home/jovyan/GEDI/results/disturbance`
3. Then: `python analysis/attribution.py country --iso3 BRA --matches <BRA RDS> --dist-dir /home/jovyan/GEDI/results/disturbance --attributes .../pa_attributes.csv --out /home/jovyan/GEDI/results/attribution`
   and `python analysis/attribution.py combine ...`, then `figures/04_attribution.ipynb`.
4. Global: commit (the label-tile Action builds the container), register the CWL, and submit one job
   per tile with inputs tile and shots (s3:// URL of that tile's shots file).
