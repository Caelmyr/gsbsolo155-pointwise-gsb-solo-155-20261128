# PrismBench

PrismBench is a local workbench for documenting original raster detector views of visible-light spectra. Extract a detector row to read candidate lamp peaks and relative optical doublets. Save a line and select that finding on a same-grid view in **Line flux check**. Separate tools read dark offsets, flat response, stored channel clipping, the spatial stripe envelope, and observed lamp drift.

```bash
docker compose up --build -d
```

Open [the local workbench](http://127.0.0.1:8205/) and choose **Open lamp PB-4**. The lamp, repeat, flat and dark views are clearly labeled synthetic exercises. The app records the source scale, detector orientation and optional native detector mask, then saves and verifies its visible image measurements and archives.

Normalized RGB luminance and raw channel clipping are documented relative image measurements. Physical flux, wavelength calibration and detector electrons require separate calibration. [European Southern Observatory overview of spectroscopy](https://www.eso.org/public/teles-instr/technology/spectroscopy/)
