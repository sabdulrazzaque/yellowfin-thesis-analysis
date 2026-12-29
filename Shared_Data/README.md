# Shared_Data (empty on purpose)

The input data are not public. They belong to WWF-Pakistan and are kept out of the repository by `.gitignore`.

Files the scripts expect (set their paths with the environment variables listed in the main README):

- Observer database (`CBOP_DB`): WWF-Pakistan crew-based observer data, tuna gillnet fishery, 2012–2018 (.xlsx).
- Laboratory database (`LAB_DB_PATH`): yellowfin port-sampling data, Karachi Fish Harbour, 2025–2026 (.xlsx).
- Map layers (`CBOP_LAYERS`): Marine Regions shapefiles for Pakistan (EEZ, 12 nm, 24 nm); free from https://www.marineregions.org
- Optional land layer (`CBOP_LAND`): Natural Earth 10 m land; free from https://www.naturalearthdata.com
- `Scripts_Observers/vessel_list.txt`: the vessels in the study; use `vessel_list_example.txt` as the template.

Data requests: WWF-Pakistan, Marine Programme, Karachi.
