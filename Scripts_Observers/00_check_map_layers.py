"""
00_check_map_layers.py  -  check that every Marine Regions shapefile is found, read and drawn.
Run this BEFORE 01 (and any time a layer looks missing). Needs geopandas.

Outputs
  tables/QC_layers_inventory.csv   one row per .shp: how it was recognised, CRS, geometry, feature counts,
                                   attribute columns, whether Pakistan features were found
  maps/M00a_layer_panels.png       one small map per layer (Pakistan part dark, neighbours light grey)
  maps/M00b_all_layers.png         all layers together, as they appear on the thesis maps
"""
import importlib, cbop_config
importlib.reload(cbop_config)          # always use the latest cbop_config.py (Jupyter caches modules)
from cbop_config import *

try:
    import geopandas as gpd
except ImportError:
    raise SystemExit("geopandas is not installed. In a notebook cell run:  %pip install geopandas  then restart the kernel.")

folder = Path(MARINE_REGIONS_DIR)
print("Folder:", folder, "| exists:", folder.exists())
shp = sorted(folder.rglob("*.shp")) if folder.exists() else []
print(f".shp files found (incl. sub-folders): {len(shp)}")
for f in shp:
    missing = [ext for ext in (".shx", ".dbf", ".prj") if not f.with_suffix(ext).exists()]
    print(f"  {f.relative_to(folder)}" + (f"   !! missing {missing}" if missing else ""))

print("\nReading layers for the Pakistan area", LAYER_BBOX)
layers = load_map_layers()

rows = []
for f in shp:
    kind, label, style, prio = classify_layer(f.stem)
    L = next((L for L in layers if L["file"] == str(f)), None)
    try:
        info = gpd.read_file(f, rows=1)
        crs = info.crs.to_string() if info.crs else "none (assumed EPSG:4326)"
        cols = ", ".join(c for c in info.columns if c != "geometry")
    except Exception as e:
        crs, cols = f"read error: {e}", ""
    rows.append({
        "file": str(f.relative_to(folder)), "recognised_as": label, "kind": kind,
        "used_for_zone_of_positions": ZONE_LABELS.get(prio, "no") if prio else "no",
        "crs": crs, "geometry": L["geom"] if L else "",
        "features_used (Pakistan)": len(L["gdf"]) if L else 0,
        "features_neighbours": len(L["gdf_other"]) if L else 0,
        "pakistan_found_in_attributes": L.get("pak_matched") if L else "",
        "drawn": "yes" if L else "NO - no features in area or read error",
        "attribute_columns": cols})
inv = pd.DataFrame(rows)
save_table(inv, "QC_layers_inventory", index=False)
if len(inv):
    print("\n", inv[["file", "recognised_as", "geometry", "features_used (Pakistan)", "features_neighbours", "drawn"]].to_string(index=False))
else:
    print("\nNo layer files found in LAYERS_DIR - check the path in cbop_config.py")

if not layers:
    raise SystemExit("No layers could be read - see messages above.")

xlim, ylim = map_extent(pd.Series(dtype=float), pd.Series(dtype=float), layers)
print("\nMap area:", xlim, ylim)

# ---- one panel per layer
n = len(layers); ncol = 3; nrow = int(np.ceil(n / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(11, 3.6 * nrow), squeeze=False)
for a, L in zip(axes.flat, layers):
    g, oth = L["gdf"], L["gdf_other"]
    if len(oth):
        (oth.boundary if L["geom"] == "poly" else oth).plot(ax=a, color="#c9c8c2", linewidth=0.6)
    if L["geom"] == "poly":
        g.plot(ax=a, color="#e3eefa", edgecolor=C_BAR, linewidth=0.8)
    else:
        g.plot(ax=a, color=C_BAR, linewidth=1.0, markersize=6)
    a.set_xlim(xlim); a.set_ylim(ylim); a.set_aspect(1 / np.cos(np.radians(np.mean(ylim))))
    a.set_title(f"{L['name']}\n-> {L['label']} ({len(g)} used, {len(oth)} neighbours)", fontsize=8)
    a.tick_params(labelsize=7)
for a in axes.flat[n:]:
    a.set_visible(False)
fig.tight_layout()
savefig(fig, "M00a_layer_panels", MAP_DIR)

# ---- all layers together
fig, ax = base_map(layers, xlim, ylim, "Marine Regions layers used on the thesis maps")
layer_legend(ax)
savefig(fig, "M00b_all_layers", MAP_DIR)
print("\nOpen maps/M00a_layer_panels.png and maps/M00b_all_layers.png to check every layer.")
