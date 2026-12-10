# Convert Info

Convert a FloMart geographic info MAT file to NetCDF4 with section metadata, coarse assignment maps, and the georeferenced fine assignment raster.

Run the launcher from the repository root with the shared [Geo Conda environment](../../README.md#1-set-up-the-environment).

```bash
app_flomart_geo/tools/convert_info_mat2nc/app_flomart_info_exec.sh
app_flomart_geo/tools/convert_info_mat2nc/app_flomart_info_exec.sh \
  --config app_flomart_geo/tools/convert_info_mat2nc/app_flomart_info_misa.json
```

The launcher runs `app_flomart_convert_info_mat2nc_main.py`.
See the [manual](../../../docs/geo/tools/convert_info.rst) for the settings and algorithm.

The default configuration is [Metauro](app_flomart_info_metauro.json). Each example reads `info_{domain}.mat` and writes `info_{domain}.nc` in the sibling workspace's `geo_data/info` folder. Relative paths resolve from the selected JSON file. Use `--overwrite` to replace an existing NetCDF file.

The converter supports classic and v7.3 FloMart info files. It decodes MATLAB section cells, preserves variable names and raster values, and derives fine-grid pixel centres from the MAT bounds. Set `parameters.raster_row_order` to `north_to_south` or `south_to_north` to describe the stored fine-grid row order. Both settings preserve the data array and determine the direction of its northing coordinates.

In QGIS, select the `AreeCompetenza` layer. In the supplied Misa file, the fine raster's row order follows the workspace assignment-area GeoTIFF. Sampled fine-grid labels align with the expanded coarse map when one grid is flipped north–south. The conversion preserves both arrays as stored.
