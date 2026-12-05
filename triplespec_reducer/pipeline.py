"""
The reduction of a night, step by step, on the plan night.organize() made.

    flat       cal/flat.fits                      TS41CALS_MKFLAT
    wavecal    cal/<source>_wavecal.fits          TS41CALS_MKWAVECAL (Sky; CuHeAr for 'arcs')
    extract    proc/<source>_specNNNN.fits         XSPEXTOOL, A-B, every pair
    combine    proc/<source>_comb.fits             XCOMBSPEC
    telluric   proc/<source>_tellspec.fits         XTELLCOR (the standard's file)
               proc/<source>_tc.fits               (the corrected target)
    merge      proc/<source>_merged.fits           XMERGEORDERS
    clean      proc/<source>_clean.fits            XCLEANSPEC (only when asked)

Every setting defaults to the IDL tool's own default. Where the IDL asks the
user to pick something -- an aperture position, a continuum window, a
region to measure the telluric shift on -- a choice is made here, written
into <source>_log.json with its value, and can be overridden.

In the IDL tool every extraction, combination and correction is set up
anew, so each target (and each standard) can have its own settings. Here
the Options are the night's, and a target's `settings` in the plan
(night.json) override them for that target alone: {"psfradius": 4.0,
"apradius": 2.0} for one standard, {"scaleorder": 4} for one target.
"""

import functools
import json
import os
import re
import time
from dataclasses import dataclass, field, asdict, fields, replace

import numpy as np

from triplespec_reducer import (idl as I, flat as F, wavecal as W, extract as E, combine as C,
                                telluric as T, merge as M, clean as CL)
from triplespec_reducer.instrument import read_instrfile, read_atran, read_modefile
from triplespec_reducer.night import Night


@dataclass
class Options:
    """Every knob, at the IDL default unless noted."""
    # xspextool
    flatfield: bool = True
    errorprop: bool = True
    ybuffer: int = 1
    atmosthresh: float = 0.4
    psnaps: int = 2                     # an A-B pair or combined pairs: a positive and a negative beam
    psnaps_single: int = 2              # A and A-Sky: xspextool keeps PSNAPS (2) there too; 1-4
    findmode: str = "auto"              # auto | guess | fixed
    guess: list = None                  # Guess / Fix: one list of positions (arcsec) for every order
    trace: bool = True                  # False: Use Ap Positions (no tracing); Fix implies it
    psbgsub: bool = True                # PS BG Subtraction (PSBGSUB=1); it also switches optimal on
    optimal: bool = None                # None: as the IDL GUI, on with the background; False with the
                                        # background on is a sum with background (not in the TS4 GUI)
    psfradius: float = 2.2              # PSPSFRAD, arcsec
    medprofile: bool = False            # Median Profile
    ps_orders: list = None              # PS Orders: None for all
    xs_orders: list = None              # XS Orders: None for all
    xsbgsub: bool = True                # XS BG Subtraction (XSBGSUB=1)
    bdpixthresh: float = 7.0            # Bad Pix Thresh (BADPIXELTHRESH); only without a wavecal file
    no_wavecal: bool = False            # a blank Full Wavecal Name: extraction in pixels (1D)
    apradius: float = 1.0
    psbgstart: float = 2.5
    psbgwidth: float = 5.0
    psbgdeg: int = 1
    tracestep: int = 5
    tracesumap: int = 5
    tracewinthresh: float = 3.0
    tracesigthresh: float = 0.0         # ts4_soar.dat 0.1, read by xspextool with FIX(): 0
    tracedeg: int = 1
    xs_positions: list = None           # None: the profile peak of each pair
    xs_radii: list = None
    xs_bg: str = "0-2,13-15"            # ts4_soar.dat XSBG
    xs_bgdeg: int = 0
    xs_background: bool = False         # IDL default: not subtracted (see extract.py)
    wavecal_offset: float = None        # None: automatic cross-correlation (the default)
    wavecal_frames: dict = None         # source -> frames to calibrate on (default: its own, or the arcs)
    wavecal_arctype: dict = None        # source -> 'Sky' | 'CuHeAr Arc'
    short_lines: str = "abort"          # a line with too few points stops the wavecal, as in IDL;
                                        # 'skip' leaves it out (not IDL)
    mode: str = "A-B"                   # A-B | A | A-Sky
    combine_images: bool = False        # XSPEXTOOL_COMBINEIMGS before extracting
    combimg_stat: str = "Robust Mean (Std Error)"   # ts4_soar.dat COMBSTAT
    combimg_thresh: float = 8.0
    abba2abab: bool = True              # applied only to sequences whose pairs alternate (ABBA),
                                        # the choice an IDL user makes by hand for them
    combimg_subtract_sky: bool = False
    sky_frames: list = None             # A-Sky: frames combined into the sky
    signs: list = None                  # override the aperture signs
    store_trace: bool = False
    import_trace: str = None
    # xcombspec
    scaleorder: int = 5                 # the tutorial: "usually order 4 or 5"
    statistic: str = "Robust Weighted Mean"
    combthresh: float = 8.0
    correct_shapes: bool = False
    combine_apertures: bool = False
    scale_spectra: bool = True          # 'Scale Spectra' (the tutorial scales; IDL leaves it to the user)
    scale_mode: str = "Median"          # XMC_SCALESPEC 'Scale to': Median | Spectrum | None
    scale_range: tuple = None           # (w0, w1) um; None: the middle 80% of the order; 'auto':
                                        # the longest clear stretch of it (ATRAN), as one would pick
    scale_spectrum: int = None          # for 'Spectrum': the reference, 0-based
    prune: dict = None                  # source -> [dict(order, aperture, remove=[i..], regions=[(w0, w1[, spectra])])]
    flag_colour: float = 10.0           # not in Spextool: note an exposure whose colour (each order's level
                                        # against the scale order's) departs from the others' by more (%)
    drop_colour: float = None           # not in Spextool: leave such exposures out above this (%)
    leave_out: list = None              # frame numbers whose spectra are not combined (their frames are still
                                        # extracted, as the sky of their pair): an exposure left out by hand
    drop_faint: float = None            # not in Spextool: leave out an exposure fainter than the brightest
                                        # by more than this (%), in the scale order (light lost at the slit)
    scale_to_brightest: bool = False    # not in Spextool: scale the exposures to the brightest one instead of
                                        # their median (slit losses and clouds only remove light)
    combine_basic: bool = False         # xcombspec /BASIC header
    # xtellcor
    kernel_order: int = 6               # Pa delta, as the TS4 README advises
    normreg: list = field(default_factory=lambda: [[0.990, 0.997], [1.013, 1.020]])
    normdegree: int = 3                 # the tutorial's choice; XMC_CONKERN's own field starts at 1
    linereg: list = field(default_factory=lambda: [0.997, 1.013])
    tcmethod: str = "Deconvolution"
    propstdunc: bool = True
    scale_lines: str = "kernel"         # H I line depths: 'kernel' (XTELLCOR's start, every line at the
                                        # kernel's scale) or 'auto' (Estimate Scale on each line in clear sky)
    tell_power: object = None           # not in Spextool: the telluric lines raised to a power, for a
                                        # standard at another airmass: a number, 'airmass' or 'auto'
    units: str = "ergs s-1 cm-2 A-1"
    tension: float = 10.                # not a control in IDL TS4, where it is 10
    telluric_model: bool = False        # XTELLCOR 'Model': also write <source>_tc_modVega.fits
    basic_standards: dict = None        # standard -> dict(temp=K, restore=True): XTELLCOR_BASIC,
                                        # for a standard that is not an A0 V star
    telluric_from: dict = None          # source -> an existing telluric file: XTELLCOR_FINISH
    vshift: float = None                # override the measured Vega velocity
    shift_regions: dict = None          # order -> [w0, w1]; None: chosen from ATRAN
    find_shift: bool = True
    # xmergeorders
    anchor: int = 3
    merge_scales: dict = None           # order -> factor, or 'auto' (needs merge_regions)
    merge_trims: dict = None            # order -> (spectrum, side, wavelength) or a list of them
    merge_regions: dict = None          # order -> (w0, w1) or 'overlap', for 'auto' scales
    merge_unweighted: bool = False      # not in Spextool 4.1: XMERGEORDERS stops on it
    merge_sum: bool = False             # not in Spextool 4.1 either
    # xcleanspec
    clean: bool = False
    clean_method: str = "Savitzky-Golay"
    workers: int = 0                    # parallel processes for wavecal and extraction; 0: automatic
    sgwin: float = None
    sgdeg: int = 2
    fwhm: float = None

    @classmethod
    def tutorial(cls):
        """The choices made in the SOAR TripleSpec tutorial (Dahmer-Hahn)."""
        return cls(normdegree=3, xs_bg="2-6,32-36", scaleorder=5)

    @classmethod
    def idl_defaults(cls):
        """Exactly what the IDL panels start with, where that differs from the above."""
        return cls(normdegree=1)


# the settings of each step, for per-target settings and the checks on them
STEP_FIELDS = {
    "extract": ("mode", "combine_images", "combimg_stat", "combimg_thresh", "abba2abab",
                "combimg_subtract_sky", "sky_frames", "flatfield", "errorprop", "ybuffer",
                "atmosthresh", "psnaps", "psnaps_single", "findmode", "guess", "trace", "psbgsub",
                "optimal", "psfradius", "medprofile", "ps_orders", "xs_orders", "xsbgsub",
                "bdpixthresh", "no_wavecal", "apradius", "psbgstart", "psbgwidth", "psbgdeg",
                "tracestep", "tracesumap", "tracewinthresh", "tracesigthresh", "tracedeg",
                "xs_positions", "xs_radii", "xs_bg", "xs_bgdeg", "xs_background", "signs",
                "store_trace", "import_trace"),
    "combine": ("scaleorder", "statistic", "combthresh", "correct_shapes", "combine_apertures",
                "scale_spectra", "scale_mode", "scale_range", "scale_spectrum", "combine_basic",
                "flag_colour", "drop_colour", "drop_faint", "scale_to_brightest", "leave_out"),
    "telluric": ("kernel_order", "normreg", "normdegree", "linereg", "tcmethod", "propstdunc", "scale_lines",
                 "tell_power", "units", "tension", "telluric_model", "vshift", "shift_regions", "find_shift"),
    "merge": ("anchor", "merge_scales", "merge_trims", "merge_regions", "merge_unweighted", "merge_sum"),
    "clean": ("clean", "clean_method", "sgwin", "sgdeg", "fwhm"),
}
# what sets the flux a spectrum is extracted with: a target and its standard should agree
FLUX_FIELDS = ("mode", "combine_images", "psbgsub", "optimal", "psfradius", "apradius",
               "medprofile", "psbgstart", "psbgwidth", "psbgdeg")


def with_settings(options, settings):
    """`options` with a target's own settings; unknown names are refused."""
    if not settings:
        return options
    names = {f.name for f in fields(Options)}
    bad = sorted(set(settings) - names)
    if bad:
        raise ValueError(f"Unknown setting(s) {', '.join(bad)}; the names are those of Options.")
    return replace(options, **settings)


def _scoped(method):
    """Run a per-target step with that target's options (and restore the caller's after)."""
    @functools.wraps(method)
    def run(self, source, *args, **kwargs):
        prev = self._scope
        self._scope = self.opt(source)
        try:
            return method(self, source, *args, **kwargs)
        finally:
            self._scope = prev
    return run


def _bg_regions(text):
    out = []
    for part in str(text).split(","):
        a, b = part.split("-")
        out.append((float(a), float(b)))
    return out


def E_reduce(files, *a, **k):
    from triplespec_reducer.extract import reduce_pair
    return reduce_pair(files or [], *a, **k)


class Reducer:
    """Runs the steps for a Night, writing every product and a log per source."""

    def __init__(self, night, options=None, progress=None, force=False):
        self.n = night
        self.base = options or Options()
        self._scope = None
        self.say = progress or (lambda *a: None)
        self.force = force
        os.makedirs(night.cal_dir, exist_ok=True)
        os.makedirs(night.proc_dir, exist_ok=True)
        os.makedirs(night.qa_dir, exist_ok=True)
        self._flat = None
        self._wc = {}
        self._atran = None

    # ------------------------------------------------------------- settings
    @property
    def o(self):
        """The options in force: the current target's while a step runs for it, else the night's."""
        return self._scope or self.base

    @o.setter
    def o(self, value):
        self.base = value

    def opt(self, source):
        """The options for `source`: the night's, with the target's own settings from the plan."""
        try:
            s = self.n.seq(source)
        except StopIteration:
            return self.base
        return with_settings(self.base, getattr(s, "settings", None) or {})

    def flux_mismatch(self, source, standard):
        """The extraction settings that differ between a target and its standard, as text."""
        a, b = self.opt(source), self.opt(standard)
        diff = [f"{k} {getattr(a, k)} / {getattr(b, k)}" for k in FLUX_FIELDS if getattr(a, k) != getattr(b, k)]
        if not diff:
            return ""
        return (f"{source} and its standard {standard} were extracted differently ("
                + ", ".join(diff) + "): the flux calibration then carries the difference in the "
                "fraction of light each extraction keeps.")

    # ------------------------------------------------------------- helpers
    def log(self, source, step, **entries):
        path = self.n.path(source, "log", "json")
        d = {}
        if os.path.exists(path):
            with open(path) as fh:
                d = json.load(fh)
        d[step] = dict(entries, time=time.strftime("%Y-%m-%d %H:%M:%S"))
        with open(path, "w") as fh:
            json.dump(d, fh, indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v))

    def _raw(self, names):
        return [self.n.frame(x).path for x in names]

    def flatinfo(self):
        if self._flat is None:
            self._flat = F.read_flat(self.n.flat_path())
        return self._flat

    def atran(self):
        if self._atran is None:
            self._atran = read_atran(self.flatinfo()["rp"])
        return self._atran

    def wcinfo(self, source):
        if source not in self._wc:
            self._wc[source] = W.read_wavecal(self.n.wavecal_path(source),
                                              rotation=self.flatinfo()["rotation"])
        return self._wc[source]

    # ------------------------------------------------------------- steps
    def flat(self):
        out = self.n.flat_path()
        if os.path.exists(out) and not self.force:
            return out
        self.say("flat", "Building the flat")
        r = F.make_flat(self._raw(self.n.flats_on), self._raw(self.n.flats_off) or None,
                        badpixmask="instrument", progress=lambda s: self.say("flat", s))
        F.write_flat(out, r)
        self._flat = None
        self.log("night", "flat", on=self.n.flats_on, off=self.n.flats_off,
                 rms=r["rms"], xranges=r["xranges"])
        return out

    def wavecal(self, source):
        out = self.n.wavecal_path(source)
        if os.path.exists(out) and not self.force:
            return out
        if source == "arcs":
            files, kind = self._raw(self.n.arcs), "CuHeAr Arc"
        else:
            files, kind = self._raw(self.n.seq(source).frames), "Sky"
        # the Wavecal Images and the type are the user's free choice in xspextool
        if (self.o.wavecal_frames or {}).get(source):
            files = self._raw(self.o.wavecal_frames[source])
        kind = (self.o.wavecal_arctype or {}).get(source, kind)
        self.say("wavecal", f"Calibrating {source} on {kind}")
        r = W.make_wavecal(files, self.flatinfo(), arctype=kind,
                           progress=lambda s: self.say("wavecal", s), offset=self.o.wavecal_offset,
                           short_lines=self.o.short_lines)
        W.write_wavecal(out, r)
        W.write_wavecal_qa(r, out[:-5])
        self._wc.pop(source, None)
        self.last_log = dict(type=kind, frames=[os.path.basename(f) for f in files],
                             offset=r["offset"], rms_angstrom=r["sol1d"]["rms"],
                             nlines=r["sol1d"]["nlines"],
                             stats=[{k: v for k, v in s.items() if k in ("order", "nlines", "spatial_rms",
                                                                         "wave_rms_pix")} for s in r["stats"]])
        self.log(source, "wavecal", **self.last_log)
        return out

    @_scoped
    def _extract_kwargs(self, source, wcname, single=False):
        o = self.o
        return dict(atran=None if o.no_wavecal else self.atran(), apradius=o.apradius,
                    psbg=(o.psbgstart, o.psbgwidth, int(o.psbgdeg)),
                    npeaks=len(o.guess) if o.findmode != "auto" and o.guess else
                    (o.psnaps_single if single else o.psnaps),
                    findmode=o.findmode, guess=o.guess, trace=o.trace, psbgsub=o.psbgsub,
                    optimal=o.optimal, psfradius=o.psfradius, medprofile=o.medprofile,
                    ps_orders=o.ps_orders, xs_orders=o.xs_orders, xsbgsub=o.xsbgsub,
                    bdpixthresh=o.bdpixthresh, tracestep=o.tracestep, sumap=o.tracesumap,
                    winthresh=o.tracewinthresh, sigthresh=o.tracesigthresh,
                    tracedeg=o.tracedeg, ybuffer=o.ybuffer, atmosthresh=o.atmosthresh,
                    flatname=os.path.basename(self.n.flat_path()),
                    wavecalname="" if o.no_wavecal else os.path.basename(self.n.wavecal_path(wcname)),
                    signs=o.signs, flatfield=o.flatfield, errorprop=o.errorprop,
                    trace_in=o.import_trace,
                    trace_out=self.n.path(source, "trace", "dat") if o.store_trace else None)

    def _xs_kwargs(self, files, mode, combined=None, sky=None):
        """The extended-source settings; positions from the profile peak unless typed."""
        from triplespec_reducer import extract as E
        o = self.o
        pos = o.xs_positions
        if pos is None:
            fl, wc = self.flatinfo(), self._wc_current
            work, _, _, _ = E.load_image(files, fl, mode=mode, combined=combined, sky=sky)
            at = (None, None) if o.no_wavecal else self.atran()
            prof = E.mkspatprof2d(work, fl["omask"], wc["wavecal"], wc["spatcal"],
                                  fl["slith_arc"] / fl["slith_pix"], o.ybuffer,
                                  *at, o.atmosthresh)
            p, _ = E.findpeaks(prof, 1, mode="auto")
            pos = [float(np.round(np.nanmedian(p[:, 0]), 1))]
        return dict(xs_positions=pos, xs_radii=o.xs_radii or [o.apradius] * len(pos),
                    xsbg=_bg_regions(o.xs_bg), xsbgdeg=o.xs_bgdeg, xs_background=o.xs_background)

    @_scoped
    def units(self, source):
        """What one extraction is made from: pairs, single frames, or one combined image."""
        s = self.n.seq(source)
        o = self.o
        if o.combine_images and s.pattern != "A-B":
            return [("combined", [f for pr in s.pairs for f in pr])]
        if o.mode == "A-Sky":
            return [("A-Sky", [f]) for f, b in s.beams.items() if b != "sky"]
        if o.mode == "A":
            return [("A", [f]) for f in s.frames]
        if s.pattern == "single":
            return [("A", [s.frames[0]])]
        return [("A-B", list(p)) for p in s.pairs]

    @_scoped
    def _sky(self, source):
        from triplespec_reducer import combineimgs as CI
        s = self.n.seq(source)
        o = self.o
        skyframes = o.sky_frames or [f for f, b in s.beams.items() if b == "sky"]
        sky = os.path.join(self.n.cal_dir, f"{source}_sky.fits")
        if not os.path.exists(sky) or self.force:
            CI.combine_images(self._raw(skyframes), sky, mode="A",
                              statistic=o.combimg_stat, thresh=o.combimg_thresh)
        return sky

    @_scoped
    def extract_unit(self, source, k):
        """One unit of units(source): extract it, write its spectra, return a log entry."""
        from triplespec_reducer import combineimgs as CI
        s = self.n.seq(source)
        o = self.o
        fl = self.flatinfo()
        wcname = s.wavecal_from
        wc = self._wc_current = W.no_wavecal(fl) if o.no_wavecal else self.wcinfo(wcname)
        mode, frames = self.units(source)[k]
        if mode == "combined":
            out = self.n.path(source, "specall")
            if os.path.exists(out) and not self.force:
                return None, [out]
            cimg = self.n.path(source, "combimg")
            self.say("extract", f"{source}: combining {len(frames)} frames into one image")
            CI.combine_images(self._raw(frames), cimg, mode="A-B",
                              statistic=o.combimg_stat, thresh=o.combimg_thresh,
                              abba2abab=o.abba2abab and s.pattern == "ABBA",
                              subtract_sky=o.combimg_subtract_sky, flatinfo=fl)
            kw = self._extract_kwargs(source, wcname)
            if s.source == "extended":
                kw.update(self._xs_kwargs([], "A", combined=cimg))
            r = E_reduce(None, fl, wc, [out], source=s.source, mode="A", combined=cimg, **kw)
            return (dict(combined=os.path.basename(cimg), frames=frames,
                         positions_found=np.round(r["positions"], 3).tolist(),
                         signs=r["signs"].tolist(), written=[os.path.basename(out)]), r["written"])
        sky = self._sky(source) if mode == "A-Sky" else None
        ops = [self.n.spectrum_path(source, f) for f in frames] + [None]
        if os.path.exists(ops[0]) and not self.force:
            return None, [p for p in ops[:2] if p and os.path.exists(p)]
        self.say("extract", f"{source}: {mode} {k + 1} of {len(self.units(source))}")
        kw = self._extract_kwargs(source, wcname, single=mode != "A-B")
        if s.source == "extended":
            kw.update(self._xs_kwargs(self._raw(frames), mode, sky=sky))
        r = E_reduce(self._raw(frames), fl, wc, ops, source=s.source, mode=mode, sky=sky, **kw)
        return (dict(frames=frames, mode=mode, positions=kw.get("xs_positions"),
                     positions_found=np.round(r["positions"], 3).tolist(),
                     signs=r["signs"].tolist(),
                     written=[os.path.basename(p) for p in r["written"]]), r["written"])

    @_scoped
    def _log_extract(self, source, entries, left_out=()):
        s = self.n.seq(source)
        o = self.o
        if entries:
            self.log(source, "extract", source_type=s.source, pattern=s.pattern, wavecal=s.wavecal_from,
                     mode="combined image" if o.combine_images else o.mode, pairs=entries,
                     xs_background=o.xs_background if s.source == "extended" else None,
                     notes=[f"{' - '.join(fr)} left out: {msg}" for fr, msg in left_out])

    @_scoped
    def _left_out(self, source, refused):
        """
        A pair the IDL tool refuses (an aperture off the slit, overlapping
        apertures: its own messages) is left out, as the IDL user would
        leave it out; the target fails only when every unit is refused.
        """
        units = self.units(source)
        out = [(units[k][1], msg.split(": ", 1)[-1]) for k, msg in sorted(refused)]
        for fr, msg in out:
            self.say("extract", f"{source}: {' - '.join(fr)} left out: {msg}")
        if len(out) == len(units):
            raise ValueError(f"every unit was refused: {out[0][1]}")
        return out

    @_scoped
    def extract(self, source):
        """
        Every pair (A-B), every frame (A, A-Sky), or one combined image,
        through xspextool's extraction. Returns the spectra written.
        """
        s = self.n.seq(source)
        if not os.path.exists(self.n.wavecal_path(s.wavecal_from)):
            self.wavecal(s.wavecal_from)
        written, entries, refused = [], [], []
        for k in range(len(self.units(source))):
            try:
                e, w = self.extract_unit(source, k)
            except ValueError as err:
                refused.append((k, f"ValueError: {err}"))
                continue
            written += w
            if e:
                entries.append(e)
        self._log_extract(source, entries, self._left_out(source, refused))
        return written

    @_scoped
    def spectra(self, source):
        s = self.n.seq(source)
        if self.o.combine_images and os.path.exists(self.n.path(source, "specall")):
            return [self.n.path(source, "specall")]
        out = []
        for f in s.frames:
            p = self.n.spectrum_path(source, f)
            if os.path.exists(p):
                out.append(p)
        return out

    @_scoped
    def combine(self, source, files=None):
        """XCOMBSPEC on the source's spectra (or on `files`); the loaded stack stays in self.loaded."""
        out = self.n.path(source, "comb")
        if os.path.exists(out) and not self.force and files is None:
            return out
        files = files or self.spectra(source)
        if not files:
            files = self.extract(source)
        o = self.o
        notes = []
        if o.leave_out:
            out_n = {int(x) for x in o.leave_out}
            num = lambda f: int(re.search(r"spec(\d+)", os.path.basename(f)).group(1))     # noqa: E731
            gone = [f for f in files if num(f) in out_n]
            if gone and len(gone) < len(files):
                files = [f for f in files if f not in gone]
                notes.append("left out as asked: " + ", ".join(os.path.basename(f) for f in gone))
        self.say("combine", f"{source}: combining {len(files)} spectra")
        L = C.load(files, combine_apertures=o.combine_apertures)
        colours, cnotes = self.exposure_colours(L, files)
        notes += cnotes
        if o.drop_colour is not None and len(files) > 2:
            worst = {i: max(abs(v) for v in c.values()) for i, c in enumerate(colours[1])}
            drop = [i for i, v in worst.items() if v > o.drop_colour]
            if drop and len(drop) < len(files) - 1:
                keep = [f for i, f in enumerate(files) if i not in drop]
                notes.append("left out for their colour (not in Spextool): " +
                             ", ".join(os.path.basename(files[i]) for i in drop))
                files = keep
                L = C.load(files, combine_apertures=o.combine_apertures)
        levels = self.exposure_levels(L)
        if o.drop_faint is not None and len(files) > 1:
            drop = [i for i, v in enumerate(levels) if v < (1 - o.drop_faint / 100) * np.nanmax(levels)]
            if drop and len(drop) < len(files):
                notes.append(f"left out as more than {o.drop_faint:g}% fainter than the brightest exposure "
                             "(not in Spextool): " + ", ".join(
                                 f"{os.path.basename(files[i])} ({100 * (levels[i] / np.nanmax(levels) - 1):+.0f}%)"
                                 for i in drop))
                files = [f for i, f in enumerate(files) if i not in drop]
                L = C.load(files, combine_apertures=o.combine_apertures)
                levels = self.exposure_levels(L)
        mode, ref = o.scale_mode, o.scale_spectrum
        if o.scale_to_brightest and len(files) > 1 and np.isfinite(levels).any():
            mode, ref = "Spectrum", int(np.nanargmax(levels))
            notes.append(f"scaled to the brightest exposure, {os.path.basename(files[ref])} (not in Spextool)")
        for pr in (o.prune or {}).get(source, []):
            C.prune(L, pr["order"], aperture=pr.get("aperture", 1), remove=pr.get("remove", ()),
                    regions=pr.get("regions", ()))
        scales = {}
        for ap in range(1, L["naps"] + 1):
            if o.scale_spectra:
                srange = o.scale_range
                if srange == "auto":
                    srange = self.clear_range(L["ospc"][ap - 1][L["orders"].index(o.scaleorder)][0, 0])
                    notes.append(f"scaled over {srange[0]:.4f}-{srange[1]:.4f} um" if srange else
                                 "no clear stretch long enough: scaled over the middle 80% of the order")
                sc, mr = C.scale(L, o.scaleorder, aperture=ap, srange=srange, mode=mode, spectrum=ref)
                scales[ap] = sc
            if o.correct_shapes and C.correct_shapes(L, aperture=ap) is False:
                notes.append(f"aperture {ap}: the spectral shapes were not corrected, as XCOMBSPEC "
                             "does not correct them for apertures that are not combined")
        C.combine(L, statistic=o.statistic, thresh=o.combthresh)
        C.write(out, L, basic=o.combine_basic)
        self.loaded = L
        for ap, sc in scales.items():
            med = np.median(sc)
            for f, v in zip(files, sc):
                if v <= 0 or v > 3 * med or v < med / 3:
                    notes.append(f"{os.path.basename(f)} needed a scale of {v:.3g} (median {med:.3g}): "
                                 "look at it, and leave it out if it is not like the others.")
        self.log(source, "combine", files=[os.path.basename(f) for f in files],
                 scaleorder=self.o.scaleorder, scales={k: v.tolist() for k, v in scales.items()},
                 scale_spectra=o.scale_spectra, scale_mode=mode, scale_range=o.scale_range,
                 scale_spectrum=ref, prune=(o.prune or {}).get(source, []),
                 statistic=self.o.statistic, thresh=self.o.combthresh, colours=colours[1],
                 colour_spread=colours[0], drop_faint=o.drop_faint, scale_to_brightest=o.scale_to_brightest,
                 levels=[round(float(v / np.nanmax(levels)), 4) for v in levels] if np.isfinite(levels).any() else [],
                 notes=notes)
        return out

    def exposure_levels(self, L, aperture=1):
        """Each exposure's median flux over the middle 80% of the scale order (not in Spextool)."""
        orders = L["orders"]
        ref = self.o.scaleorder if self.o.scaleorder in orders else orders[len(orders) // 2]
        st = L["ospc"][aperture - 1][orders.index(ref)][:, 1, :]
        n = st.shape[1]
        with np.errstate(all="ignore"):
            return np.nanmedian(st[:, int(0.1 * n):int(0.9 * n)], axis=1)

    def exposure_colours(self, L, files, aperture=1):
        """
        Not in Spextool: how each exposure's colour departs from the others'.

        For every exposure and order, the median flux over the order's middle
        80% relative to the median of all exposures, divided by the same ratio
        in the scale order: 0% when the exposure has the shape of the others.
        Slit losses that change with seeing and guiding change it; a target
        or standard whose exposures disagree passes that to its spectrum.
        Returns ((largest departure %, per order), [per exposure: order -> %]),
        and notes for departures above Options.flag_colour.
        """
        o = self.o
        orders = L["orders"]
        ref = o.scaleorder if o.scaleorder in orders else orders[len(orders) // 2]
        lev = np.full((len(files), len(orders)), np.nan)
        for j in range(len(orders)):
            st = L["ospc"][aperture - 1][j][:, 1, :]
            n = st.shape[1]
            mid = st[:, int(0.1 * n):int(0.9 * n)]
            with np.errstate(all="ignore"):
                lev[:, j] = np.nanmedian(mid, axis=1)
        with np.errstate(all="ignore"):
            rel = lev / np.nanmedian(lev, axis=0)
            col = 100 * (rel / rel[:, [orders.index(ref)]] - 1)
        per = [{str(orders[j]): (round(float(col[i, j]), 2) if np.isfinite(col[i, j]) else None)
                for j in range(len(orders))} for i in range(len(files))]
        spread = {str(orders[j]): round(float(np.nanmax(np.abs(col[:, j]))), 2)
                  for j in range(len(orders)) if np.isfinite(col[:, j]).any()}
        notes = []
        if len(files) > 1 and o.flag_colour is not None:
            for i, f in enumerate(files):
                bad = {k: v for k, v in per[i].items() if v is not None and abs(v) > o.flag_colour}
                if bad:
                    worst = max(bad, key=lambda k: abs(bad[k]))
                    notes.append(f"{os.path.basename(f)}: its colour departs from the other exposures' by "
                                 f"{bad[worst]:+.1f}% in order {worst} (against order {ref}); slit losses or "
                                 "guiding. Look at it, and leave it out if it is not like the others.")
        for i, c in enumerate(per):
            per[i] = {k: v for k, v in c.items() if v is not None}
        return (spread, per), notes

    def shift_regions(self, st):
        """
        A region per order to measure the telluric shift on, from ATRAN.

        The IDL user drags across a stretch where the corrected spectrum
        wiggles. Here it is the 0.03 um stretch of the order where the
        atmosphere has the most structure without being opaque, tried in
        order of that structure until the best shift is not at the edge of
        XMC_FINDSHIFT's search.
        """
        aw, at = self.atran()
        cands = {}
        for n, o in enumerate(st["objorders"]):
            w = st["obj"]["spec"][n * st["objnaps"], 0]
            w = w[np.isfinite(w)]
            lo, hi = w.min() + 0.01, w.max() - 0.01
            step = 0.005
            res = []
            for a in np.arange(lo, hi - 0.03, step):
                z = (aw >= a) & (aw <= a + 0.03)
                if z.sum() < 10:
                    continue
                t = at[z]
                if np.min(t) < 0.2:
                    continue
                res.append((float(np.std(t)), [round(float(a), 4), round(float(a + 0.03), 4)]))
            res.sort(key=lambda r: -r[0])
            cands[o] = [r[1] for r in res[:12]]
        return cands

    def clear_range(self, wave, thresh=0.9, smallest=0.1):
        """
        The longest stretch of an order's middle 80% where ATRAN stays above
        `thresh`: the region one would drag over with 's' in XCOMBSPEC to
        scale on. None when it is shorter than `smallest` of the order.
        """
        aw, at = self.atran()
        w = np.sort(np.asarray(wave, dtype=float)[np.isfinite(wave)])
        lo, hi = w[0] + 0.1 * (w[-1] - w[0]), w[-1] - 0.1 * (w[-1] - w[0])
        w = w[(w > lo) & (w < hi)]
        ok = np.interp(w, aw, at) > thresh
        best, start = (0, 0), None
        for i, v in enumerate(np.append(ok, False)):
            if v and start is None:
                start = i
            elif not v and start is not None:
                if i - start > best[1] - best[0]:
                    best = (start, i)
                start = None
        if best[1] - best[0] < 2 or w[best[1] - 1] - w[best[0]] < smallest * (hi - lo) / 0.8:
            return None
        return (float(w[best[0]]), float(w[best[1] - 1]))

    def auto_line_scales(self, st, clear=0.95):
        """
        XMC_SCALELINES' Estimate Scale on every H I line whose surroundings
        the atmosphere leaves clear (the model transmission above `clear`
        over the line's window and as far again on each side), over a window
        of 0.25% of the line's wavelength (less where lines crowd). The
        kernel's own line is left at the kernel's scale. An estimate is kept
        only when it lies within 0.5-1.5 and makes the telluric spectrum
        smoother over the window by at least 20%; otherwise the line keeps
        the kernel's scale. Returns the scales set, per order.
        """
        aw, at = self.atran()
        hl = np.sort(st["hlines"])
        kern = self.o.linereg
        done = {}

        def roughness(o, reg):
            w, _, _, tel = T._interactive_telluric(st, o)
            z = (w > reg[0]) & (w < reg[1]) & np.isfinite(tel) & (tel > 0)
            if z.sum() < 8:
                return None
            y = np.log(tel[z])
            x = w[z] - w[z].mean()
            return float(np.std(y - np.polyval(np.polyfit(x, y, 1), x)))

        for o in st["stdorders"]:
            cp = st["cpoints"][o]
            w = st["std"]["spec"][st["stdorders"].index(o), 0]
            wmin, wmax = np.nanmin(w), np.nanmax(w)
            for j in range(1, cp.shape[0] - 1):
                h = float(cp[j, 0])
                if kern[0] <= h <= kern[1]:
                    continue
                others = hl[np.abs(hl - h) > 1e-6]
                half = min(0.0025 * h, 0.45 * float(np.min(np.abs(others - h))) if others.size else 1.)
                reg = [h - half, h + half]
                z = (aw > h - 2 * half) & (aw < h + 2 * half)
                if reg[0] <= wmin or reg[1] >= wmax or not z.any() or at[z].min() < clear:
                    continue
                old = float(cp[j, 1])
                before = roughness(o, reg)
                try:
                    v = T.estimate_scale(st, o, reg)
                except Exception:                   # noqa: BLE001 - the fit failed: keep the start
                    v = None
                v = None if v is None else float(np.atleast_1d(v)[0])
                after = roughness(o, reg) if v is not None else None
                if (v is None or not (0.5 <= v <= 1.5) or before is None or after is None
                        or after > 0.8 * before):
                    cp[j, 1] = old
                    continue
                done[f"{o}/{h:.5f}"] = round(v, 4)
        return done

    @_scoped
    def telluric(self, source):
        s = self.n.seq(source)
        out = self.n.path(source, "tc")
        tell = self.n.path(source, "tellspec")
        if os.path.exists(out) and not self.force:
            return out
        if not s.standard:
            raise ValueError(f"{source} has no telluric standard assigned.")
        std = self.n.seq(s.standard)
        if not (np.isfinite(std.bmag) and np.isfinite(std.vmag)):
            raise ValueError(f"Enter B and V for {std.object} before the telluric step.")
        sp, tp = self.combine(std.name), self.combine(source)
        o = self.o
        if (o.telluric_from or {}).get(source):
            return self._telluric_finish(source, o.telluric_from[source], tp, out)
        if (o.basic_standards or {}).get(std.name):
            return self._telluric_basic(source, std, sp, tp, out)
        self.say("telluric", f"{source}: with {std.name}")
        st = T.load(sp, tp, std.bmag, std.vmag)
        T.conkernel(st, order=o.kernel_order, normreg=o.normreg, normdegree=o.normdegree,
                    linereg=o.linereg, method=o.tcmethod)
        if o.vshift is not None:
            st["vshift"] = np.float32(o.vshift)                # FLOAT fields in XTELLCOR
        st["tension"] = np.float32(o.tension)
        T.initial_points(st)
        line_scales = self.auto_line_scales(st) if o.scale_lines == "auto" else None
        T.contellspec(st, units=o.units)
        chosen, notes = {}, []

        def find_shifts():
            if not o.find_shift:
                return
            cands = {k: [v] for k, v in (o.shift_regions or {}).items()} or self.shift_regions(st)
            for n, order in enumerate(st["objorders"]):
                for ap in range(1, st["objnaps"] + 1):
                    done = False
                    for reg in cands.get(order, []):
                        try:
                            sh, _ = T.getshift(st, order, ap, srange=reg)
                            chosen[f"{order}/{ap}"] = dict(region=reg, shift=sh)
                            done = True
                            break
                        except ValueError:
                            st["shift"][n, ap - 1] = 0.0
                    if not done:
                        notes.append(f"order {order}: no region gave a shift inside +-1.5 px; 0 used")

        find_shifts()
        powers = self.depth_powers(st, notes) if o.tell_power not in (None, 1, 1.0) else None
        if powers:
            notes[:] = [x for x in notes if "no region gave a shift" not in x]
            find_shifts()                       # the shifts again, on the rescaled correction
        if abs(float(st["dairmass"])) > 0.1:
            notes.append(f"the standard is {abs(float(st['dairmass'])):.2f} away in airmass (more than 0.1): "
                         "expect residual telluric lines; a closer standard, or tell_power, helps")
        mismatch = self.flux_mismatch(source, std.name)
        if mismatch:
            notes.append(mismatch)
            self.say("telluric", mismatch)
        T.corrected(st, propstdunc=o.propstdunc)
        T.write(out, st, tellpath=tell, std_name=std.object, model=o.telluric_model,
                vegapath=self.n.path(source, "tc_modVega") if o.telluric_model else None)
        self.log(source, "telluric", standard=std.name, bmag=std.bmag, vmag=std.vmag,
                 sptype=std.sptype, dairmass=st["dairmass"], vshift=st["vshift"],
                 scale=st["scale"], maxdev=st["maxdev"], rmsdev=st["rmsdev"],
                 kernel_order=o.kernel_order, normreg=o.normreg, normdegree=o.normdegree,
                 linereg=o.linereg, shifts=chosen, line_scales=line_scales, tell_power=powers, notes=notes)
        if powers:
            from astropy.io import fits as _f
            for path in (out, tell):
                if os.path.exists(path):
                    with _f.open(path, mode="update") as h:
                        for order, b in powers.items():
                            h[0].header[f"TPOW{order:02d}"] = (b["beta"], "telluric depth power (not Spextool)")
        return out

    def depth_powers(self, st, notes):
        """
        Not in Spextool: each order's telluric absorption raised to a power
        (Options.tell_power: a number, 'airmass' for X_target / X_standard, or
        'auto', the power leaving the target smoothest in absorbing regions).
        Applied to st['tellspec']; returns order -> dict(beta, rms, rms_before).
        """
        o = self.o
        out, betas = {}, {}
        for order in st["objorders"]:
            if o.tell_power == "auto":
                r = T.best_depth_power(st, order)
                if r is None:
                    continue
                b, rb, r1 = r
                if rb > 0.97 * r1:              # less than 3% better: not worth changing
                    continue
                out[order] = dict(beta=b, rms=round(rb, 5), rms_before=round(r1, 5))
            else:
                b = (float(st["objairmass"]) / float(st["stdairmass"]) if o.tell_power == "airmass"
                     else float(o.tell_power))
                out[order] = dict(beta=round(b, 3))
            betas[order] = out[order]["beta"]
        if betas:
            T.apply_depth_power(st, betas)
            notes.append("telluric depth power (not in Spextool): " +
                         ", ".join(f"order {k} {v['beta']:.3f}" for k, v in out.items()))
        return out

    def _shifts(self, st, getshift, source):
        """Per order and aperture, the shift on the first ATRAN region that gives one (or 0)."""
        chosen, notes = {}, []
        if not self.o.find_shift:
            return chosen, notes
        cands = {k: [v] for k, v in (self.o.shift_regions or {}).items()} or self.shift_regions(st)
        for n, order in enumerate(st["objorders"]):
            for ap in range(1, st["objnaps"] + 1):
                for reg in cands.get(order, []):
                    try:
                        sh, _ = getshift(st, order, ap, srange=reg)
                        chosen[f"{order}/{ap}"] = dict(region=reg, shift=float(sh))
                        break
                    except ValueError:
                        T.set_shift(st, order, ap, 0.0)
                else:
                    notes.append(f"order {order}, aperture {ap}: no region gave a shift inside +-1.5 px; 0 used")
        return chosen, notes

    def _telluric_basic(self, source, std, sp, tp, out):
        """XTELLCOR_BASIC: the target divided by a standard of any type, a blackbody restoring its continuum."""
        b = self.o.basic_standards[std.name]
        self.say("telluric", f"{source}: with {std.name} (not an A0 V star: divided, blackbody of {b.get('temp')} K)")
        st = T.load_basic(sp, tp)
        chosen, notes = self._shifts(st, T.getshift_basic, source)
        T.tellcor_basic(st, restore=b.get("restore", True), temp=b.get("temp"), vmag=std.vmag, units=self.o.units)
        T.write_basic(out, st, std_name=os.path.basename(sp))
        if st.get("airmass_warning"):
            notes.append("the standard and the target differ by more than 0.1 in airmass")
        mismatch = self.flux_mismatch(source, std.name)
        if mismatch:
            notes.append(mismatch)
        self.log(source, "telluric", route="xtellcor_basic", standard=std.name, temp=b.get("temp"),
                 restore=b.get("restore", True), vmag=std.vmag, shifts=chosen, notes=notes)
        return out

    def _telluric_finish(self, source, tellfile, tp, out):
        """XTELLCOR_FINISH: an existing telluric spectrum applied to this target."""
        self.say("telluric", f"{source}: with the telluric spectrum {os.path.basename(tellfile)}")
        st = T.load_finish(tellfile, tp)
        chosen, notes = self._shifts(st, T.getshift_finish, source)
        T.tellcor_finish(st)
        T.write_finish(out, st)
        if st.get("airmass_warning"):
            notes.append("the telluric spectrum and the target differ by more than 0.1 in airmass")
        self.log(source, "telluric", route="xtellcor_finish", telluric_file=tellfile, shifts=chosen, notes=notes)
        return out

    @_scoped
    def merge(self, source):
        out = self.n.path(source, "merged")
        if os.path.exists(out) and not self.force:
            return out
        tp = self.telluric(source)
        from astropy.io import fits as _f
        with _f.open(tp) as h:
            d = h[0].data
            spec = d.astype(d.dtype.newbyteorder("="))     # as MC_READSPEC reads it
            hdr = h[0].header
        orders = [int(t) for t in str(hdr["ORDERS"]).split(",")]
        naps = int(hdr["NAPS"])
        results = []
        for ap in range(1, naps + 1):
            m, used, done = M.merge_orders(spec, orders, naps=naps, aperture=ap,
                                           anchor=self.o.anchor, scales=self.o.merge_scales,
                                           trims=self.o.merge_trims, regions=self.o.merge_regions,
                                           nonidl_unweighted=self.o.merge_unweighted,
                                           nonidl_sum_flux=self.o.merge_sum)
            p = out if naps == 1 else self.n.path(source, f"merged_ap{ap}")
            M.write(p, m, hdr, used, done, aperture=ap, source=os.path.basename(tp))
            results.append(p)
            self.log(source, "merge" if naps == 1 else f"merge_ap{ap}", anchor=self.o.anchor,
                     sequence=done, scales=used)
        return results[0]

    @_scoped
    def clean(self, source):
        out = self.n.path(source, "clean")
        mp = self.merge(source)
        cube, hdr, two_d = CL.read(mp)
        sm, hist = CL.smooth(cube, method=self.o.clean_method, sgwin=self.o.sgwin,
                             sgdeg=self.o.sgdeg, fwhm=self.o.fwhm,
                             slitw_pix=I.fxpar(hdr, "SLTW_PIX"))
        CL.write(out, sm, hdr, hist, two_d)
        self.log(source, "clean", method=self.o.clean_method, history=hist)
        return out

    # ------------------------------------------------------------- everything
    def _pool(self):
        n = self.o.workers or max(1, min(16, (os.cpu_count() or 2) - 2))
        return n

    def _fail(self, source, step, message):
        if source not in self.failures:
            self.failures[source] = (step, message)
            self.say(step, f"FAILED for {source}: {message}")

    def _guard(self, source, step, fn, *args, record=None):
        """Run one step for one target; a failure is noted and the night goes on."""
        try:
            return fn(*args)
        except Exception as e:                  # noqa: BLE001 - reported, not hidden
            msg = f"{type(e).__name__}: {e}"
            if record is not None:
                record[source] = msg
            else:
                self._fail(source, step, msg)

    def run(self, sources=None, steps=("flat", "wavecal", "extract", "combine", "telluric", "merge")):
        """
        The steps for `sources` and their standards. Wavelength solutions and
        extractions are independent of one another and run in parallel
        processes; each process runs the same code on the same inputs, so
        the products do not depend on how many there are.
        """
        sci = [s.name for s in self.n.sequences if s.role == "science"]
        sources = sources or sci
        self.failures = {}
        if "flat" in steps:
            self.flat()                      # nothing can go on without it
        needed_stds = {self.n.seq(x).standard for x in sources if self.n.seq(x).standard}
        everyone = list(dict.fromkeys(list(needed_stds) + list(sources)))
        ok = lambda x: x not in self.failures
        nw = self._pool()
        if "wavecal" in steps:
            todo = [w for w in dict.fromkeys(self.n.seq(x).wavecal_from for x in everyone)
                    if self.force or not os.path.exists(self.n.wavecal_path(w))]
            bad = {}
            if nw > 1 and len(todo) > 1:
                self.say("wavecal", f"{len(todo)} solutions on {min(nw, len(todo))} processes")
                for (w,), entry in _parallel(self, "wavecal", [(w,) for w in todo], nw):
                    if isinstance(entry, _Failed):
                        bad[w] = entry.message
                    else:
                        self.log(w, "wavecal", **entry)
            else:
                for w in todo:
                    self._guard(w, "wavecal", self.wavecal, w, record=bad)
            for x in everyone:
                w = self.n.seq(x).wavecal_from
                if w in bad:
                    self._fail(x, "wavecal", f"wavelength solution from {w}: {bad[w]}")
        if "extract" in steps:
            todo = [x for x in everyone if ok(x)]
            jobs = [(x, k) for x in todo for k in range(len(self.units(x)))]
            if nw > 1 and len(jobs) > 1:
                self.say("extract", f"{len(jobs)} extractions on {min(nw, len(jobs))} processes")
                entries = {x: [] for x in todo}
                refused = {x: [] for x in todo}
                for (x, k), res in _parallel(self, "extract_unit", jobs, nw):
                    if isinstance(res, _Failed) and res.message.startswith("ValueError"):
                        refused[x].append((k, res.message))
                    elif isinstance(res, _Failed):
                        self._fail(x, "extract", f"unit {k + 1}: {res.message}")
                    elif res[0]:
                        entries[x].append((k, res[0]))
                for x in todo:
                    if ok(x):
                        left = self._guard(x, "extract", self._left_out, x, refused[x])
                        if ok(x):
                            self._log_extract(x, [e for _, e in sorted(entries[x], key=lambda t: t[0])], left)
            else:
                for x in todo:
                    self._guard(x, "extract", self.extract, x)
        if "combine" in steps:
            for x in everyone:
                if ok(x):
                    self._guard(x, "combine", self.combine, x)
        for x in sources:
            std = self.n.seq(x).standard
            if ok(x) and std and not ok(std) and ("telluric" in steps or "merge" in steps):
                self._fail(x, "telluric", f"its standard {std} failed")
            if ok(x) and "telluric" in steps:
                self._guard(x, "telluric", self.telluric, x)
            if ok(x) and "merge" in steps:
                self._guard(x, "merge", self.merge, x)
            if ok(x) and (self.o.clean or "clean" in steps):
                self._guard(x, "clean", self.clean, x)
        if self.failures:
            self.say("summary", f"{len(self.failures)} target(s) not finished:")
            for x, (step, msg) in self.failures.items():
                self.say("summary", f"  {x}: {step}: {msg}")
        return {x: self.n.products(x) for x in sources}


# ------------------------------------------------------------- parallel workers

_WORKER = {}


def _worker_reducer(night, options, force):
    r = _WORKER.get("r")
    if r is None or _WORKER.get("key") != (night.out_dir, repr(options), force):
        r = Reducer(night, options, force=force)
        _WORKER.update(r=r, key=(night.out_dir, repr(options), force))
    return r


class _Failed:
    """A worker's exception, carried back to the parent as text."""
    def __init__(self, message):
        self.message = message


def _run_job(args):
    night, options, force, method, job = args
    r = _worker_reducer(night, options, force)
    try:
        if method == "wavecal":
            # The worker returns what the log needs; only the parent writes logs.
            r.log = lambda *a, **k: None
            r.wavecal(job[0])
            return job, r.last_log
        return job, getattr(r, method)(*job)
    except Exception as e:                      # noqa: BLE001 - reported by the parent
        return job, _Failed(f"{type(e).__name__}: {e}")


def _parallel(red, method, jobs, nworkers):
    """Run red.<method>(*job) for every job in a pool of processes, yielding (job, result)."""
    import concurrent.futures as cf
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    args = [(red.n, red.o, red.force, method, j) for j in jobs]
    with cf.ProcessPoolExecutor(max_workers=min(nworkers, len(jobs)), mp_context=ctx) as ex:
        futs = {ex.submit(_run_job, a): a[4] for a in args}
        done = 0
        for f in cf.as_completed(futs):
            done += 1
            red.say(method.split("_")[0], f"{done} of {len(jobs)} done")
            yield f.result()
