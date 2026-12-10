# Regional discharge quantiles

Extract discharge values from the regional return-period maps at the chosen assignment-area section cells. Run from the repository root with the shared [Geo Conda environment](../README.md#1-set-up-the-environment).

```bash
app_flomart_geo/quantiles/app_flomart_quantiles_exec.sh
```

The [Metauro settings](app_flomart_quantiles_metauro.json) write `regionalizzazione/quantiles_Metauro.csv` in the sibling workspace with the header `section_name,2,5,10,20,50,100,150,200`. Pass `--config PATH` for another dataset, `--time 5 10 20` to select columns, or `--overwrite` to replace the CSV. Paths in the JSON are relative to that JSON file.

The section CSV supplies zero-based `row` and `column` indices counted from the north and west. The app checks each section cell against `marche.choice.txt`. The quantile rasters use the same array indices and have a half-cell header offset. The configuration records that offset in column and row units.

The CSV reports discharge values rounded to one decimal place.

`Diga_Tavernelle` has NoData in all eight maps at its selected cell `(130, 284)`. The Metauro configuration samples the entire series from the immediately upstream channel cell `(130, 283)`, whose drainage area is approximately 1,248.80 km². The launcher logs use of the fallback. Other rows use the chosen section cells directly.
