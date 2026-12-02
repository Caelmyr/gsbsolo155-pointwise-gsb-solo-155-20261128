# PrismBench

PrismBench is a local workbench for documenting original raster detector views of visible-light spectra. Extract a detector row to read candidate lamp peaks and relative optical doublets. Save a line and select that finding on a same-grid view in **Line flux check**. Separate tools read dark offsets, flat response, stored channel clipping, the spatial stripe envelope, and observed lamp drift.

```bash
docker compose up --build -d
```

Open [the local workbench](http://127.0.0.1:8205/) and choose **Open lamp PB-4**. The lamp, repeat, flat and dark views are clearly labeled synthetic exercises. The app records the source scale, detector orientation and optional native detector mask, then saves and verifies its visible image measurements and archives.

Choose **Open wedge card** for the quartz wedge exercise. **Quartz wedge fitting order** reads the six green-channel power codes on the wedge-free teaching card (monitor, through and cross exit for the short- and long-wave columns), signs one in-range thickness and axis angle for a single wedge, and records which light-path promise is delivered and which is surrendered. **Wedge flux recheck** selects the saved order against a same-grid rephoto, checks every monitor/through/cross code on its own half-cell range with per-shot monitor normalization, and lists every compatible installation. A finding can only be verified when all required cells have native readings and every compatible installation honours every signed promise.

Normalized RGB luminance and raw channel clipping are documented relative image measurements. Physical flux, wavelength calibration and detector electrons require separate calibration. [European Southern Observatory overview of spectroscopy](https://www.eso.org/public/teles-instr/technology/spectroscopy/)
