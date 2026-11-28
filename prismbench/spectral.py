"""Read native detector coordinates and optical intensities in short spectra."""

from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks

from .colour import luminance_from_frame
from .spatial import image_points
from .values import InputError, integer, rounded, value_range


@dataclass(frozen=True)
class DispersionRow:
    row: int
    columns: np.ndarray
    radiance: np.ndarray
    original: np.ndarray
    marks: list


def native_dispersion(frame, params):
    if frame.metadata.dispersion_axis == "vertical":
        raise InputError("Use a horizontal detector dispersion axis for the row tools.")
    if params.get("points") is None:
        y = frame.shape[0]//2
        points = [[0,y],[frame.shape[1]-1,y]]
    else:
        points = image_points(params.get("points"), frame.shape, "Detector row endpoints", 2, 2).tolist()
    (first,y),(last,after) = sorted(points)
    if int(round(y))!=int(round(after)) or round(last)-round(first)<4:
        raise InputError("Mark a horizontal detector row with at least five source columns.")
    row = int(round(y))
    columns = np.arange(round(first),round(last)+1,dtype=int)
    light, support = luminance_from_frame(frame)
    return DispersionRow(row, columns, light[row,columns], support[row,columns],
                         [[int(columns[0]),row],[int(columns[-1]),row]])


def detected_peaks(trace, minimum_value, minimum_prominence, separation):
    valid = trace.original & np.isfinite(trace.radiance)
    found, properties = find_peaks(np.where(valid, trace.radiance,-1),
        height=minimum_value, prominence=minimum_prominence,distance=separation)
    entries = []
    for loc, contrast in zip(found, properties["prominences"], strict=True):
        if loc<=0 or loc>=len(valid)-1 or not valid[loc-1:loc+2].all():
            continue
        entries.append({"detector_column":int(trace.columns[loc]), "detector_row":trace.row,
                        "trace_index":int(loc),"peak_luminance":rounded(trace.radiance[loc],6),
                        "profile_prominence":rounded(contrast,6)})
    return entries


def line_state(frame, params):
    trace = native_dispersion(frame,params)
    minimum = value_range(params.get("minimum_peak_luminance",.31),"Minimum visible lamp peak",.005,.99)
    prominence = value_range(params.get("minimum_prominence",.04),"Minimum observed peak prominence",.004,.95)
    separation = integer(params.get("minimum_separation_px",3),"Minimum distance between peak columns",1,50)
    peaks = detected_peaks(trace,minimum,prominence,separation)
    main = np.full(frame.shape,np.nan)
    valid = np.zeros(frame.shape,dtype=bool)
    chosen = np.zeros_like(valid)
    main[trace.row,trace.columns] = trace.radiance
    valid[trace.row,trace.columns] = trace.original
    for peak in peaks:
        chosen[trace.row,peak["detector_column"]] = True
    return trace,peaks,{"main":main,"support":valid,"path":valid,"selection":chosen}


def lamp_profile(frame, params):
    trace,peaks,arrays = line_state(frame,params)
    return {
        "title":"Lamp-line profile","annotation":trace.marks,
        "statistics":{"requested_columns":len(trace.columns),"original_columns":int(trace.original.sum()),
                      "peaks":len(peaks)},
        "peaks":peaks,"profile":{"offset_mm":[rounded(x*frame.metadata.mm_per_pixel,5) for x in trace.columns],
                                "luminance":[rounded(x,6) for x in trace.radiance]},
        "legend":"Extracts the visible original detector row; measured peaks are optical candidates.",
    },arrays


def doublet_ledger(frame, params):
    trace,peaks,arrays = line_state(frame,params)
    pairs = []
    for a,b in zip(peaks[::2],peaks[1::2]):
        first,last = a["trace_index"],b["trace_index"]
        span = trace.radiance[first:last+1]
        original = trace.original[first:last+1]
        masked_valley = np.nanmin(span) if original.all() else None
        weak = min(a["peak_luminance"],b["peak_luminance"])
        pairs.append({"left":a,"right":b,"gap_pixels":last-first,"original_span_pixels":int(original.sum()),
                      "whole_native_interval":bool(original.all()),"valley_luminance":rounded(masked_valley,6),
                      "weaker_peak_minus_valley":rounded(weak-masked_valley,6) if masked_valley is not None else None,
                      "sum_peaks":rounded(a["peak_luminance"]+b["peak_luminance"],6)})
    strongest = max(pairs,key=lambda pair:pair["sum_peaks"],default=None)
    return {
        "title":"Line doublet ledger","annotation":trace.marks,
        "statistics":{"original_columns":int(trace.original.sum()),"observed_peaks":len(peaks),"display_pairs":len(pairs)},
        "guide":{"left":[strongest["left"]["detector_column"],trace.row],
                 "right":[strongest["right"]["detector_column"],trace.row]} if strongest else None,
        "guidance":{"position":[strongest["left"]["detector_column"],trace.row],"grid":list(frame.shape)}
                   if strongest else None,
        "peaks":peaks,"pairs":pairs,
        "legend":"Lists adjacent non-reused pairs in original left-to-right order, with their observed valley readings.",
    },arrays


def flux_check(frame, params):
    light,native = luminance_from_frame(frame)
    x = integer(params.get("x",frame.shape[1]//2),"Line centre column",0,frame.shape[1]-1)
    y = integer(params.get("y",frame.shape[0]//2),"Line centre row",0,frame.shape[0]-1)
    aperture = integer(params.get("aperture_half_px",1),"Integration aperture half width",1,16)
    side = integer(params.get("background_width_px",2),"Each continuum window width",1,18)
    columns = np.arange(frame.shape[1])
    evaluate = np.abs(columns-x)
    signal = evaluate<=aperture
    reference = (evaluate>aperture)&(evaluate<=aperture+side)
    native_signal = signal&native[y]
    native_reference = reference&native[y]
    reference_median = float(np.median(light[y,native_reference])) if native_reference.any() else None
    valid_count = int(native_signal.sum())
    flux = float((light[y,native_signal]-reference_median).sum()) if valid_count and reference_median is not None else None
    read = np.zeros(frame.shape,dtype=bool)
    chosen = np.zeros_like(read)
    read[y] = native_signal|native_reference
    chosen[y] = native_signal
    return {
        "title":"Line flux check","annotation":[[x,y]],
        "statistics":{"original_aperture_pixels":valid_count,"requested_aperture_pixels":2*aperture+1,
                      "original_reference_pixels":int(native_reference.sum()),"background_median":rounded(reference_median,6),
                      "relative_aperture_flux":rounded(flux,6)},
        "decision":{"usable":bool(flux is not None and flux>0),"reason":"The original aperture has measurable positive relative light." if flux is not None and flux>0 else "The measured aperture provides insufficient positive light."},
        "legend":"Background-subtracted relative light in original pixel units, with measured sideband support.",
    },{"main":np.where(read,light,np.nan),"support":read,"selection":chosen}
