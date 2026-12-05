"""
The command line.

    triplespec-reducer                         the desktop interface
    triplespec-reducer gui [RAW]               the same, with a raw folder filled in
    triplespec-reducer organize RAW OUT        read a night and write OUT/night.json
    triplespec-reducer reduce OUT [SOURCE ...] run every step from OUT/night.json
    triplespec-reducer products OUT SOURCE     list what exists for SOURCE
    triplespec-reducer quick [RAW] [OUT]       a quick look: reduce, picture and summarise
    triplespec-reducer list [RAW]              the sources in a folder, from their headers

'tsr' is the short name of 'triplespec-reducer'; RAW is this folder when not given.
"""

import argparse
import json
import os
import sys
import time


def _progress(t0):
    return lambda step, msg="": print(f"[{time.time() - t0:7.1f} s] {step:9s} {msg}", flush=True)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] == "gui":
        from triplespec_reducer.gui.launch import main as gui
        return gui([sys.argv[0]] + argv[1:2])
    p = argparse.ArgumentParser(prog=os.path.basename(sys.argv[0]),
                                description="SOAR TripleSpec 4.1 reduction, following the steps of Spextool.",
                                epilog="With no arguments, or with 'gui [RAW]', it opens the desktop interface.")
    sub = p.add_subparsers(dest="cmd", required=True)
    o = sub.add_parser("organize", help="read a night's headers and propose the plan")
    o.add_argument("raw")
    o.add_argument("out")
    o.add_argument("--no-simbad", action="store_true", help="do not look the standards up on SIMBAD")
    o.add_argument("--bv", nargs="+", default=[], metavar="STAR=B,V",
                   help="B and V of standards, used instead of SIMBAD")
    o.add_argument("--bv-file", metavar="FILE",
                   help="your list of standards, one 'STAR B V [TYPE]' per line, used instead of SIMBAD")
    r = sub.add_parser("reduce", help="run the steps on a plan")
    r.add_argument("out", help="the output folder holding night.json")
    r.add_argument("sources", nargs="*", help="science targets (default: all)")
    r.add_argument("--steps", default="flat,wavecal,extract,combine,telluric,merge")
    r.add_argument("--force", action="store_true", help="redo steps whose products exist")
    r.add_argument("--idl-defaults", action="store_true",
                   help="every setting exactly as the IDL panels start (kernel continuum degree 1)")
    r.add_argument("--xs-background", action="store_true",
                   help="subtract the extended-source background (the IDL tool never does)")
    r.add_argument("--combine-images", action="store_true",
                   help="average all pairs into one image before extracting")
    r.add_argument("--options", help="a JSON file of Options fields to set")
    k = sub.add_parser("quick", help="a quick look at a night or chosen frames: reduce, picture, summarise",
                       description="Reduce a night, or the frames named, with no questions asked, and write "
                                   "a picture of every spectrum and a summary of what to look at "
                                   "(OUT/quick/). For checking data at the telescope; the detailed "
                                   "reduction comes later.",
                       epilog="Frames are file names, patterns ('*HD196426*') or frame numbers "
                              "('151-154,160'). Example: tsr quick RAW --target 151-154 "
                              "--standard 163-166 --bv 7.74,7.73; or, by OBJECT name, tsr quick --target HD196426 "
                              "--standard HD210501")
    k.add_argument("raw", nargs="?", default=".", help="the folder of raw frames (default: this folder)")
    k.add_argument("out", nargs="?", help="where to write (default: RAW/tsr_quick, or ~/tsr_quick/<RAW name> when "
                                          "RAW cannot be written). Each look's results go in a new folder "
                                          "in it, OUT/<date>_<time>_<targets>, with OUT/latest pointing at "
                                          "the newest; the working files stay in OUT/work")
    k.add_argument("--target", nargs="+", default=[], metavar="NAME",
                   help="the target, by its OBJECT name (every exposure), or frames")
    k.add_argument("--standard", nargs="+", default=[], metavar="NAME",
                   help="its telluric standard, by OBJECT name or frames (default: chosen from the night's)")
    k.add_argument("--arcs", nargs="+", default=[], metavar="FRAMES", help="arc frames (default: those in RAW)")
    k.add_argument("--flats", nargs="+", default=[], metavar="FRAMES",
                   help="flat frames, lamps on and off (default: those in RAW)")
    k.add_argument("--bv", nargs="+", default=[], metavar="[STAR=]B,V",
                   help="B and V of the standard(s), used instead of SIMBAD")
    k.add_argument("--bv-file", metavar="FILE",
                   help="your list of standards, one 'STAR B V [TYPE]' per line, used instead of SIMBAD")
    k.add_argument("--no-simbad", action="store_true", help="do not look standards up on SIMBAD")
    k.add_argument("--water", choices=["auto", "airmass"], default=None,
                   help="raise the telluric lines to a power for a standard at another airmass (not in Spextool)")
    g = k.add_argument_group(
        "matching a detailed reduction",
        "Each of these is optional; without it the quick look chooses for itself. A value may be given "
        "for every source, or for one as NAME=value (NAME as in OBJECT, a sequence name such as "
        "A0V_HIP2731_1, or frame numbers).")
    g.add_argument("--pair", nargs="+", default=[], metavar="TARGET=STANDARD",
                   help="the standard for a target, e.g. HD196426=A0V_HD210501, or a visit: av070=A0V_HIP2731_1, "
                        "or frames: HD196426=163-166")
    g.add_argument("--leave-out", nargs="+", default=[], metavar="FRAMES",
                   help="exposures not to combine, by frame number (e.g. 152 209); their frames are still "
                        "used as the sky of their pair")
    g.add_argument("--aperture", nargs="+", default=[], metavar="[NAME=]ARCSEC",
                   help="aperture radius (default 1.0)")
    g.add_argument("--psf-radius", nargs="+", default=[], metavar="[NAME=]ARCSEC",
                   help="PSF radius (default 2.2)")
    g.add_argument("--bg", nargs="+", default=[], metavar="[NAME=]START,WIDTH",
                   help="background: where it starts and how wide it is, arcsec (default 2.5,5)")
    g.add_argument("--scale-order", nargs="+", default=[], metavar="[NAME=]N",
                   help="the order the exposures are scaled on (default 5)")
    g.add_argument("--brightest", action="store_true",
                   help="scale the exposures to the brightest one, not their median: light lost at the slit "
                        "(seeing, guiding, clouds) only lowers the flux (not in Spextool)")
    g.add_argument("--drop-faint", type=float, metavar="PERCENT",
                   help="leave out exposures fainter than the brightest by more than this (not in Spextool)")
    k.add_argument("--no-merge", action="store_true", help="stop after the telluric step")
    k.add_argument("--options", help="a JSON file of Options fields to set")
    k.add_argument("--watch", action="store_true", help="look again whenever new frames arrive (Ctrl-C stops)")
    k.add_argument("--interval", type=float, default=60, help="seconds between checks with --watch")
    ls = sub.add_parser("list", help="the sources in a folder, from their headers")
    ls.add_argument("raw", nargs="?", default=".", help="the folder of raw frames (default: this folder)")
    q = sub.add_parser("products", help="every file made for a source")
    q.add_argument("out")
    q.add_argument("source")
    a = p.parse_args(argv)

    from triplespec_reducer.night import organize, Night
    if a.cmd == "quick":
        import warnings
        warnings.filterwarnings("ignore")           # a quick look: the summary says what matters
        from triplespec_reducer import quick as Q
        raw = os.path.abspath(a.raw)
        out = os.path.abspath(a.out or Q.default_out(raw))
        extra = {}
        if a.options:
            with open(a.options) as fh:
                extra = json.load(fh)
        t0 = time.time()
        try:
            per = {k: v for k, v in dict(apradius=Q._parse_named(a.aperture), psfradius=Q._parse_named(a.psf_radius),
                                         psbg=Q._parse_named(a.bg, Q._bg),
                                         scaleorder=Q._parse_named(a.scale_order, int)).items() if v}
        except ValueError as e:
            print(f"tsr quick: could not read a value ({e})", file=sys.stderr)
            return 2
        if "psbg" in per:
            bg = per.pop("psbg")
            per["psbgstart"] = {k: v[0] for k, v in bg.items()}
            per["psbgwidth"] = {k: v[1] for k, v in bg.items()}
        if a.leave_out:
            nums = set()
            for x in a.leave_out:
                got = Q._numbers(x)
                if got is None:
                    print(f"tsr quick: --leave-out takes frame numbers, not '{x}'", file=sys.stderr)
                    return 2
                nums |= got
            per["leave_out"] = {None: sorted(nums)}
        if a.brightest:
            per["scale_to_brightest"] = {None: True}
        if a.drop_faint is not None:
            per["drop_faint"] = {None: a.drop_faint}
        kw = dict(targets=a.target, standards=a.standard, arcs=a.arcs, flats=a.flats, bv=a.bv, bv_file=a.bv_file,
                  lookup=not a.no_simbad, water=a.water, merge=not a.no_merge, extra=extra,
                  progress=_progress(t0), pairs=a.pair, per=per)
        if a.watch:
            Q.watch(raw, out, interval=a.interval, **kw)
            return 0
        try:
            n, rows, path = Q.look(raw, out, **kw)
        except ValueError as e:
            print(f"tsr quick: {e}", file=sys.stderr)
            return 2
        Q.show(rows, path)
        return 1 if any(any(f.startswith("FAILED") for f in r["flags"]) for r in rows) else 0
    if a.cmd == "list":
        from triplespec_reducer import quick as Q
        Q.list_sources(a.raw)
        return 0
    if a.cmd == "organize":
        t0 = time.time()
        from triplespec_reducer.night import read_standards
        from triplespec_reducer.quick import _parse_bv
        listed = read_standards(a.bv_file) if a.bv_file else {}
        listed.update({k: dict(B=b, V=v, sptype="A0V", simbad="")
                       for k, (b, v) in _parse_bv(a.bv).items() if k})
        n = organize(a.raw, a.out, lookup=not a.no_simbad, progress=lambda m: print(m), standards=listed)
        path = n.save()
        print(f"{len(n.frames)} frames, {len(n.sequences)} targets  ({time.time() - t0:.1f} s)")
        for s in n.sequences:
            print(f"  {s.name:34s} {s.role:9s} {s.source:9s} {s.pattern:10s} pairs {len(s.pairs):3d}  "
                  f"airmass {s.airmass:.2f}  wavecal {s.wavecal_from}  standard {s.standard or '-'}")
            for note in s.notes:
                print(f"      {note}")
        for w in n.warnings:
            print("  warning:", w)
        print("plan:", path)
        return 0
    n = Night.load(os.path.join(a.out, "night.json"))
    if a.cmd == "products":
        for step, path in n.products(a.source).items():
            print(f"{step:12s} {path}")
        return 0
    from triplespec_reducer.pipeline import Reducer, Options
    opts = Options.idl_defaults() if a.idl_defaults else Options()
    if a.xs_background:
        opts.xs_background = True
    if a.combine_images:
        opts.combine_images = True
    if a.options:
        with open(a.options) as fh:
            for k, v in json.load(fh).items():
                setattr(opts, k, v)
    t0 = time.time()
    red = Reducer(n, opts, progress=_progress(t0), force=a.force)
    prods = red.run(sources=a.sources or None, steps=tuple(a.steps.split(",")))
    for src, files in prods.items():
        print(src)
        for step, path in files.items():
            print(f"   {step:12s} {path}")
    return 1 if red.failures else 0


if __name__ == "__main__":
    sys.exit(main())
