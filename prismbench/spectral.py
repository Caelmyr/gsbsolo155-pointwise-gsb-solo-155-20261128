"""Read native detector coordinates and optical intensities in short spectra."""

from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks

from .colour import luminance_from_frame
from .spatial import image_points
from .values import InputError, integer, member, rounded, value_range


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


BALANCE_CHOICES = ("sum_peaks", "separate_weak")
DEFAULT_WEAK_PEAK_MARGIN = .04


def reported_pairs(trace, peaks, minimum_weak_margin):
    """Adjacent non-reused pairs with a fully original interval and weak-peak margin."""
    pairs = []
    gap_skips = margin_skips = 0
    for a,b in zip(peaks[::2],peaks[1::2]):
        first,last = a["trace_index"],b["trace_index"]
        span = trace.radiance[first:last+1]
        original = trace.original[first:last+1]
        whole = bool(original.all())
        if not whole:
            gap_skips += 1
            continue
        masked_valley = np.nanmin(span)
        weak = min(a["peak_luminance"],b["peak_luminance"])
        if weak-masked_valley < minimum_weak_margin:
            margin_skips += 1
            continue
        margin = rounded(weak-masked_valley,6)
        weak_left = a["peak_luminance"]<=b["peak_luminance"]
        pairs.append({"left":a,"right":b,"gap_pixels":last-first,"original_span_pixels":int(original.sum()),
                      "whole_native_interval":whole,"valley_luminance":rounded(masked_valley,6),
                      "weaker_peak_column":(a if weak_left else b)["detector_column"],
                      "weaker_peak_minus_valley":margin,
                      "sum_peaks":rounded(a["peak_luminance"]+b["peak_luminance"],6)})
    return pairs, gap_skips, margin_skips


def chosen_pair(pairs, balance):
    if balance == "sum_peaks":
        return max(pairs,key=lambda pair:pair["sum_peaks"],default=None)
    return max(pairs,key=lambda pair:(pair["weaker_peak_minus_valley"],pair["sum_peaks"]),default=None)


def doublet_ledger(frame, params):
    trace,peaks,arrays = line_state(frame,params)
    minimum_weak_margin = value_range(params.get("minimum_weak_peak_margin",DEFAULT_WEAK_PEAK_MARGIN),
                                      "Minimum weaker peak above valley",0,.99)
    balance = member(params.get("balance","sum_peaks"),BALANCE_CHOICES,"Doublet balance choice")
    pairs, gap_skips, margin_skips = reported_pairs(trace,peaks,minimum_weak_margin)
    picked = chosen_pair(pairs,balance)
    if picked is not None:
        left_column = picked["left"]["detector_column"]
        right_column = picked["right"]["detector_column"]
        weak_column = picked["weaker_peak_column"]
        if balance == "sum_peaks":
            basis = "kept the larger sum of both peak readings"
        else:
            basis = "kept the larger weaker-peak-above-valley separation"
    else:
        left_column = right_column = weak_column = None
        basis = None
    return {
        "title":"Line doublet ledger","annotation":trace.marks,
        "statistics":{"original_columns":int(trace.original.sum()),"observed_peaks":len(peaks),
                      "display_pairs":len(pairs),"balance":balance,
                      "pairs_with_unmeasured_columns":gap_skips,
                      "pairs_below_weak_peak_margin":margin_skips,
                      "adopted_left_column":left_column,"adopted_right_column":right_column,
                      "adopted_weaker_peak_column":weak_column,
                      "minimum_weak_peak_margin":rounded(minimum_weak_margin,6)},
        "adoption":{"balance":balance,"basis":basis,"minimum_weak_peak_margin":rounded(minimum_weak_margin,6),
                    "left":{"column":left_column,"row":trace.row},
                    "right":{"column":right_column,"row":trace.row},
                    "weaker_peak":{"column":weak_column,"row":trace.row}} if picked else None,
        "guide":{"left":[left_column,trace.row],"right":[right_column,trace.row]} if picked else None,
        "guidance":{"position":[left_column,trace.row],"left_column":left_column,
                    "right_column":right_column,"weaker_peak_column":weak_column,
                    "grid":list(frame.shape)} if picked else None,
        "peaks":peaks,"pairs":pairs,
        "legend":"Lists only adjacent non-reused pairs whose whole original interval is measured and whose "
                 "weaker peak clears the valley by the chosen difference; the adopted pair keeps either the "
                 "larger peak sum or the larger weaker-peak separation.",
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
    source_full = np.any(frame.rgb[y]==255,axis=1)
    aperture_clipped = native_signal&source_full
    reference_clipped = native_reference&source_full
    reference_median = float(np.median(light[y,native_reference])) if native_reference.any() else None
    valid_count = int(native_signal.sum())
    flux = float((light[y,native_signal]-reference_median).sum()) if valid_count and reference_median is not None else None
    clipped_count = int(aperture_clipped.sum())
    read = np.zeros(frame.shape,dtype=bool)
    chosen = np.zeros_like(read)
    read[y] = native_signal|native_reference
    chosen[y] = native_signal
    clipping = np.zeros_like(read)
    clipping[y] = aperture_clipped
    if clipped_count:
        reason = ("%d original aperture pixel%s stored a full 255 colour channel, so this relative flux is clipped "
                  "and cannot be accepted. The reported value is kept as read." %
                  (clipped_count,"" if clipped_count==1 else "s"))
    elif valid_count and reference_median is not None and flux is not None and flux>0:
        reason = "The original aperture has measurable positive relative light."
    elif not valid_count:
        reason = "The measured aperture provides no original pixels to sum."
    else:
        reason = "The measured aperture provides insufficient positive light."
    return {
        "title":"Line flux check","annotation":[[x,y]],
        "statistics":{"original_aperture_pixels":valid_count,"requested_aperture_pixels":2*aperture+1,
                      "original_reference_pixels":int(native_reference.sum()),
                      "background_median":rounded(reference_median,6) if reference_median is not None else None,
                      "relative_aperture_flux":rounded(flux,6) if flux is not None else None,
                      "clipped_aperture_pixels":clipped_count,
                      "clipped_reference_pixels":int(reference_clipped.sum())},
        "decision":{"usable":bool(valid_count and reference_median is not None and flux is not None
                                  and flux>0 and not clipped_count),
                    "clipped":bool(clipped_count),"reason":reason},
        "legend":"Background-subtracted relative light in original pixel units, with measured sideband support. "
                 "Any original colour channel at 255 inside the summed aperture flags the flux as clipped; "
                 "clipped sideband pixels are reported separately and do not flag the aperture.",
    },{"main":np.where(read,light,np.nan),"support":read,"selection":chosen,"clipping":clipping}
