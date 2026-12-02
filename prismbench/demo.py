"""Create clearly synthetic slit spectra and original detector calibration views."""

from datetime import datetime, timedelta, timezone

import numpy as np
from PIL import Image, ImageDraw

from .colour import linear_to_srgb
from .frame import Frame, Scene
from .wedge import BANDS, CROSS_ROW, MONITOR_ROW, THROUGH_ROW


TRAINING_SOURCE = "prismbench-pb4-synthetic-arc-v1"
TRAINING_LABEL = "Lamp PB-4 · Synthetic slit exposures"
WIDTH,HEIGHT = 462,284

WEDGE_SOURCE = "prismbench-quartz-wedge-teaching-card-v1"
WEDGE_LABEL = "Quartz wedge · Same-grid teaching card"
WEDGE_WIDTH, WEDGE_HEIGHT = 64, 48


def lamp_raster(index):
    rng = np.random.default_rng(53113)
    y,x=np.indices((HEIGHT,WIDTH))
    base = np.full((HEIGHT,WIDTH,3),(.035,.035,.04),dtype=float)
    if index in (0,1):
        axis = 140 + .00028*(x-228)**2 + 1.2*np.sin(x*.055)
        across = np.exp(-.5*((y-axis)/7.1)**2)
        positions = [(52,.52,2.2),(76,.63,2.8),(113,.56,1.8),(130,.67,2.3),
                     (186,.61,2.5),(220,.49,2.7),(257,.72,3.5),(281,.54,1.9),
                     (326,.67,2.1),(348,.58,1.7),(391,.68,2.8),(415,.59,2.0)]
        shift = .8 if index else 0
        longitudinal = .125+np.zeros((HEIGHT,WIDTH))
        for loc,value,width in positions:
            longitudinal += value*np.exp(-.5*((x-loc-shift-.004*(y-140))/width)**2)
        attenuation = 1 if index==0 else .96
        colour = np.stack([.73+.27*x/(WIDTH-1),np.full_like(x,.92,dtype=float),.97-.29*x/(WIDTH-1)],axis=2)
        base += (longitudinal*across*attenuation)[...,None]*colour
        ghost = .04*np.exp(-.5*((y-175-.01*x)/5)**2)*np.exp(-.5*((x-258)/100)**2)
        base += ghost[...,None]
    elif index==2:
        flat = .39+.074*np.cos(x*.014)+.046*np.sin(y*.029)+.014*np.sin(x*.18+y*.06)
        base[:] = np.stack([flat*.98,flat,flat*1.03],axis=2)
        base[63:88,222:244] *= .85
    elif index==3:
        dark = .031+.008*np.sin(x*.033)+.008*np.cos(y*.11)
        base[:] = dark[...,None]
        for xx, yy in ((66,63),(142,162),(213,87),(256,133),(317,112),(362,184),(408,59)):
            base[yy,xx]=(.68,.64,.54)
    fine = .005*rng.normal(size=(HEIGHT,WIDTH))+.005*np.sin(x*.033+y*.1)
    base += fine[...,None]
    return linear_to_srgb(base)


def photo(index):
    image=Image.fromarray(lamp_raster(index))
    d=ImageDraw.Draw(image)
    d.text((22,12),"PB-4 / SYNTHETIC DETECTOR FRAME",fill=(155,165,188))
    for x in range(30,430,16):
        d.line((x,259,x,264 if x%32==30 else 262),fill=(152,165,189))
    d.line((30,266,430,266),fill=(99,113,151))
    return np.asarray(image)


def survey_frames():
    started=datetime(2026,11,21,10,20,tzinfo=timezone.utc)
    outputs=[]
    labels=[("PB-4 · Arc lamp","lamp"),("PB-4 · Arc repeat","lamp"),("PB-4 · Flat detector","flat"),("PB-4 · Dark detector","dark")]
    for i,(name,kind) in enumerate(labels):
        support=np.ones((HEIGHT,WIDTH),dtype=bool)
        if i in (1,2):
            support[187:199,333:348]=False
        metadata=Scene.read({
            "name":name,"captured_at":(started+timedelta(minutes=i*6)).isoformat(),
            "instrument":"Synthetic visible spectrograph","orientation":"upright","light_mode":"unrecorded",
            "exposure_kind":kind,"dispersion_axis":"horizontal","mm_per_pixel":.02,
            "notes":"Procedural detector view. Raw image codes and luminance are relative display measurements.",
        },synthetic=True)
        outputs.append(Frame(photo(i),support,metadata))
    return outputs


# Teaching-card power codes: (monitor, through, cross) per (short, long) band.
WEDGE_SCENES = {
    "original": {
        "name": "Wedge card · Original no-wedge exposure",
        "codes": {"short": (100, 100, 0), "long": (80, 80, 0)},
        "exposure_kind": "lamp",
        "notes": "Wedge-free teaching card: both lines leave through the through exit.",
    },
    "ready": {
        "name": "Wedge card · Recheck exposure, promise honoured",
        "codes": {"short": (100, 19, 81), "long": (80, 47, 33)},
        "exposure_kind": "lamp",
        "notes": "Same-grid rephoto whose half-cell ranges keep the signed short-wave promise for every compatible install.",
    },
    "pending": {
        "name": "Wedge card · Recheck exposure, promise not guaranteed",
        "codes": {"short": (100, 20, 80), "long": (80, 48, 32)},
        "exposure_kind": "lamp",
        "notes": "Compatible installs exist but some fall short of the signed promise; keep the finding open.",
    },
    "conflict": {
        "name": "Wedge card · Recheck exposure, flux conflict",
        "codes": {"short": (100, 90, 20), "long": (80, 48, 32)},
        "exposure_kind": "lamp",
        "notes": "The exit powers cannot sum to the monitor power within the half-cell code ranges.",
    },
}


def wedge_card_raster(codes):
    image = np.zeros((WEDGE_HEIGHT, WEDGE_WIDTH, 3), dtype=np.uint8)
    positions = {
        item["band"]: {
            "column": item["column"],
            "cells": {"monitor": MONITOR_ROW, "through": THROUGH_ROW, "cross": CROSS_ROW},
        }
        for item in BANDS
    }
    for name, placement in positions.items():
        column = placement["column"]
        for role, row in placement["cells"].items():
            index = {"monitor": 0, "through": 1, "cross": 2}[role]
            code = int(codes[name][index])
            image[row, column] = (code, code, code)
    drawing = Image.fromarray(image)
    pen = ImageDraw.Draw(drawing)
    pen.text((2, 36), "WEDGE TEACHING CARD", fill=(150, 160, 170))
    for item in BANDS:
        pen.text((max(0, item["column"] - 4), 2), item["band"][0].upper(), fill=(120, 130, 140))
    return np.asarray(drawing)


def wedge_frames():
    started = datetime(2026, 11, 24, 9, 0, tzinfo=timezone.utc)
    outputs = []
    for index, (key, scene) in enumerate(WEDGE_SCENES.items()):
        support = np.ones((WEDGE_HEIGHT, WEDGE_WIDTH), dtype=bool)
        metadata = Scene.read({
            "name": scene["name"], "captured_at": (started + timedelta(minutes=index * 5)).isoformat(),
            "instrument": "Synthetic dual-exit bench", "orientation": "upright",
            "light_mode": "transmitted", "exposure_kind": scene["exposure_kind"],
            "dispersion_axis": "horizontal", "mm_per_pixel": .02,
            "notes": scene["notes"] + " Green channel stores the calibrated linear power code.",
        }, synthetic=True)
        outputs.append(Frame(wedge_card_raster(scene["codes"]), support, metadata))
    return outputs
