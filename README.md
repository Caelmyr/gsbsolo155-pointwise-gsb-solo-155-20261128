# PrismBench

PrismBench is a local workbench for documenting original raster detector views of visible-light spectra. Extract a detector row to read candidate lamp peaks and relative optical doublets. Save a line and select that finding on a same-grid view in **Line flux check**. Separate tools read dark offsets, flat response, stored channel clipping, the spatial stripe envelope, and observed lamp drift.

```bash
docker compose up --build -d
```

Open [the local workbench](http://127.0.0.1:8205/) and choose **Open lamp PB-4**. The lamp, repeat, flat and dark views are clearly labeled synthetic exercises. The app records the source scale, detector orientation and optional native detector mask, then saves and verifies its visible image measurements and archives.

**Slit carriage work order** plans a carriage walk across native detector columns in order. Each station reuses the vertical Cross-dispersion profile of its column: only complete native profiles are accepted and the slit window must stay on one continuous run of original rows whose background-subtracted positive flux collects at least the requested profile fraction. Centre-row step limits join the stations into walkable routes, and the plan compares the maximum-light and minimum-motion routes (including when one route is best at both). A saved work order has a same-grid **Slit carriage retake** panel that re-reads each saved window from the new frame's original pixels only; missing original rows and below-fraction windows are reported by column and row, and the finding can only be verified when every station is remeasured and passes.

Normalized RGB luminance and raw channel clipping are documented relative image measurements. Physical flux, wavelength calibration and detector electrons require separate calibration. [European Southern Observatory overview of spectroscopy](https://www.eso.org/public/teles-instr/technology/spectroscopy/)
