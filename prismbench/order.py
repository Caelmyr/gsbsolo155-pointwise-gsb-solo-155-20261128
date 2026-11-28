"""Spatial detector order envelopes and same-grid repeat lamp comparisons."""

import numpy as np

from .colour import luminance_from_frame
from .spatial import image_points, read_polygon
from .values import InputError, integer, rounded, value_range


def order_envelope(frame, params):
    outline, region = read_polygon(params.get("points"),frame.shape)
    light, original = luminance_from_frame(frame)
    lowest = value_range(params.get("minimum_order_luminance",.18),"Minimum spectrum-band light",.001,.95)
    required = integer(params.get("minimum_order_rows",4),"Smallest plausible stripe height",1,300)
    observed = region&original
    candidates = observed&(light>=lowest)
    outer = np.zeros(frame.shape,dtype=bool)
    rows = []
    for x in np.flatnonzero(region.any(axis=0)):
        y = np.flatnonzero(candidates[:,x])
        if y.size<required:
            continue
        start,stop = int(y[0]),int(y[-1])
        complete = observed[start:stop+1,x].all()
        outer[start,x]=outer[stop,x]=True
        rows.append({"column":int(x),"upper_original_row":start,"lower_original_row":stop,
                     "measured_span_px":int(candidates[start:stop+1,x].sum()),
                     "original_intervening_rows":bool(complete)})
    return {
        "title":"Spectral stripe envelope","annotation":outline.tolist(),
        "statistics":{"measured_columns":len(rows),"columns_with_native_interiors":sum(s["original_intervening_rows"] for s in rows),
                      "median_original_height_px":rounded(np.median([d["measured_span_px"] for d in rows]),5) if rows else None},
        "envelope":rows,"legend":"Visible original order limits in each chosen detector column; disconnected bright zones are not joined in the native plane.",
    },{"main":np.where(observed,light,np.nan),"support":observed,"edge":outer,"selection":candidates,"uncertain":region&~original}


def transverse_order(frame, params):
    marks = image_points(params.get("points"),frame.shape,"Cross-dispersion endpoints",2,2)
    if round(marks[0,0]) != round(marks[1,0]):
        raise InputError("Mark the same native detector column on a vertical trace.")
    column = int(round(marks[0,0]))
    first,last = sorted(np.rint(marks[:,1]).astype(int))
    if first==last:
        raise InputError("Choose different detector rows.")
    light, native = luminance_from_frame(frame)
    background = value_range(params.get("background_level",.08),"Continuum reference luminance",0,.88)
    span = np.arange(first,last+1)
    measured = native[span,column]
    observed = span[measured]
    readings = np.maximum(light[observed,column]-background,0)
    centroid = float(np.average(observed,weights=readings)) if readings.sum()>1e-8 else None
    part = np.zeros(frame.shape,dtype=bool)
    part[observed,column] = True
    return {
        "title":"Cross-dispersion profile","annotation":[[column,int(first)],[column,int(last)]],
        "statistics":{"original_rows":int(measured.sum()),"weighted_row":rounded(centroid,5),
                      "relative_row_flux":rounded(readings.sum(),5) if len(readings) else None},
        "profile":{"offset_mm":[rounded(y*frame.metadata.mm_per_pixel,5) for y in span],
                   "luminance":[rounded(v,6) for v in light[span,column]]},
        "legend":"One actual detector column, with original source measurements and a background-referenced centroid.",
    },{"main":np.where(part,light,np.nan),"support":part,"path":part}


def repeat_lamp(first, second, params):
    if first.shape!=second.shape or abs(first.metadata.mm_per_pixel/second.metadata.mm_per_pixel-1)>.005:
        raise InputError("Use lamp frames already on the same native detector grid and scale.")
    outline, region = read_polygon(params.get("points"),first.shape)
    a, a_native = luminance_from_frame(first)
    b, b_native = luminance_from_frame(second)
    background = value_range(params.get("background_level",.08),"Reference background luminance",0,.9)
    checked = region&a_native&b_native
    if int(checked.sum())<5:
        raise InputError("The repeat lamp comparison needs at least five original pairs.")
    ax = np.where(checked,np.maximum(a-background,0),0)
    bx = np.where(checked,np.maximum(b-background,0),0)
    ix = np.arange(first.shape[1])
    w1, w2 = ax.sum(axis=0), bx.sum(axis=0)
    x1 = float(np.average(ix,weights=w1)) if w1.sum()>1e-8 else None
    x2 = float(np.average(ix,weights=w2)) if w2.sum()>1e-8 else None
    shift = x2-x1 if x1 is not None and x2 is not None else None
    return {
        "title":"Repeat lamp drift","annotation":outline.tolist(),
        "statistics":{"paired_original_pixels":int(checked.sum()),"prior_centre_column":rounded(x1,5),
                      "repeat_centre_column":rounded(x2,5),"observed_drift_px":rounded(shift,5),
                      "observed_drift_mm":rounded(shift*first.metadata.mm_per_pixel,6) if shift is not None else None},
        "legend":"Compares observed weighted columns of the same measured region with no transformation of the source.",
    },{"main":np.where(checked,b-a,np.nan),"support":checked,"uncertain":region&~checked}
