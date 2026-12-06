# Co naprawdę zmieniło się w lesie? Zmiany terenu pod koronami z dwóch nalotów LiDAR

Projekt do aplikacji ETH SSRF 2027. Osobny od MOSS: z MOSS pochodzi tylko nalot Janowskie 2025, podpięty jako dowiązanie w `data/raw/`.

- Plan: `docs/PLAN_eth_change_janowskie_2026-12-06.md`; kierunki badawcze: `docs/PLAN_eth_research_directions_2026-12-06.md`
- Wyniki: `data/results/README.md`, `data/results/RESULTS_step4.md`
- Środowisko: `python3.12 -m venv .venv && .venv/bin/pip install rasterio numpy "laspy[lazrs]" matplotlib scipy`
- Testy: `.venv/bin/python -m unittest discover -s tests`
