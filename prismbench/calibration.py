"""Native detector dark, flat and stored-frame clipping observations."""

import numpy as np
from scipy.ndimage import label

from .colour import luminance_from_frame
from .cover import share, summaries
from .spatial import read_polygon
from .values import InputError, integer, rounded, value_range


def dark_offsets(frame, params):
    if frame.metadata.exposure_kind != "dark":
        raise InputError("Choose an original dark exposure for this offset check.")
    outline, area = read_polygon(params.get("points"),frame.shape)
    light,native = luminance_from_frame(frame)
    data = area&native
    if data.sum()<5:
        raise InputError("A dark reference needs five original source pixels.")
    tolerance = value_range(params.get("hot_from_median",.12),"Hot pixel departure from detector dark",.001,.9)
    median = float(np.median(light[data]))
    delta = light-median
    hot = data&(delta>=tolerance)
    rows = []
    for y in np.flatnonzero(area.any(axis=1)):
        use = data[y]
        if not use.any():
            continue
        rows.append({"row":int(y),"original_pixels":int(use.sum()),"median_offset":rounded(np.median(light[y,use]),6),
                     "hot_pixels":int(hot[y].sum())})
    return {
        "title":"Dark frame offsets","annotation":outline.tolist(),
        "statistics":{"original_dark_pixels":int(data.sum()),"detector_median_luminance":rounded(median,6),
                      "suspect_hot_pixels":int(hot.sum()),"measured_rows":len(rows)},
        "offsets":rows,"legend":"Records normalized light from a captured dark frame; values are not calibrated electrons.",
    },{"main":np.where(data,delta,np.nan),"support":data,"selection":hot,"uncertain":area&~native}


def flat_response(frame, params):
    if frame.metadata.exposure_kind != "flat":
        raise InputError("Choose a measured flat exposure for this response check.")
    outline, area = read_polygon(params.get("points"),frame.shape)
    light,native = luminance_from_frame(frame)
    known = area&native
    if known.sum()<8:
        raise InputError("A flat response requires eight original detector samples.")
    median = float(np.median(light[known]))
    if median<=.01:
        raise InputError("This flat field is too dim for a relative response ratio.")
    limit = value_range(params.get("maximum_relative_departure",.08),"Flat response tolerance",.002,.95)
    relative = light/median
    dark = known&(relative<1-limit)
    bright = known&(relative>1+limit)
    faults,number = label(dark|bright)
    return {
        "title":"Flat field response","annotation":outline.tolist(),
        "statistics":{"original_flat_pixels":int(known.sum()),"reference_median_luminance":rounded(median,6),
                      "below_relative_band":int(dark.sum()),"above_relative_band":int(bright.sum()),
                      "outlier_regions":int(number),"valid_within_response":share((known&~(dark|bright)).sum(),known.sum())},
        "regions":summaries(faults,relative,frame.metadata.mm_per_pixel,3,80),
        "legend":"Relative detector response to a measured flat. The underlying source remains an original photo.",
    },{"main":np.where(known,relative,np.nan),"support":known,"selection":dark|bright,"uncertain":area&~native}


def clip_regions(frame, params):
    outline, area = read_polygon(params.get("points"),frame.shape)
    light,native = luminance_from_frame(frame)
    lower = integer(params.get("black_code",0),"Stored dark clipping code",0,60)
    upper = integer(params.get("bright_code",255),"Stored light clipping code",140,255)
    group_size = integer(params.get("minimum_area_px",2),"Smallest clip component",1,50000)
    known = area&native
    dim = known&np.all(frame.rgb<=lower,axis=2)
    high = known&np.any(frame.rgb>=upper,axis=2)
    labels,count = label(dim|high)
    counts = np.bincount(labels.ravel(),minlength=count+1)
    keep = (labels>0)&(counts[labels]>=group_size)
    return {
        "title":"Detector clip regions","annotation":outline.tolist(),
        "statistics":{"original_pixels":int(known.sum()),"all_channels_dark":int(dim.sum()),
                      "at_least_one_channel_bright":int(high.sum()),"filtered_clip_regions":int(np.unique(labels[keep]).size)},
        "clips":summaries(labels*keep,light,frame.metadata.mm_per_pixel,group_size,80),
        "legend":"Clipping evidence is read from original stored channel codes, separately from displayed brightness.",
    },{"main":np.where(known,light,np.nan),"support":known,"clipping":dim|high,"selection":keep,"uncertain":area&~native}
