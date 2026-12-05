"""
A quick look: a night, or chosen frames of it, reduced with no questions asked,
for checking the data at the telescope. The detailed reduction comes later.

    tsr list                                        the sources in this folder, from their headers
    tsr quick                                       the whole night in this folder
    tsr quick --target HD196426 --standard HD210501 one source, by its OBJECT name
    tsr quick RAW --target 151-154 --standard 163-166 --bv 7.74,7.73
    tsr quick RAW --watch                           again whenever new frames arrive

What it does differently from 'Reduce everything':

* frames can be named (file names, patterns or frame-number ranges) for the
  targets and their standard, and only those are reduced; the calibrations
  (flats and arcs) are found in RAW unless named too;
* when B and V of a standard are not known (SIMBAD unreachable at the
  telescope, or not given), the telluric step still runs with B = V, which
  keeps the shape and gives fluxes only relative ones; the summary says so;
* the scale region is the clear stretch of the scale order ('auto');
* it writes a picture of every spectrum (quick/<target>.png) and a summary
  (quick/summary.md) with what to look at: how far the standard is in airmass
  and time, how much the exposures disagree in colour, the signal-to-noise,
  and every note the steps left.
"""

import fnmatch
import glob
import json
import os
import re
import time

import numpy as np

from triplespec_reducer import night as N
from triplespec_reducer.pipeline import Options, Reducer

RELATIVE_BV = (10.0, 10.0)      # B = V: the A0 V shape unreddened, the flux level arbitrary
QUICK_DIR = "quick"


# ------------------------------------------------------------- choosing frames

def _numbers(text):
    """'151-154,160' -> {151, 152, 153, 154, 160}; None when it is not such a list."""
    if not re.fullmatch(r"[\d,\-\s]+", text):
        return None
    out = set()
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        a, _, b = part.partition("-")
        a, b = int(a), int(b or a)
        out.update(range(min(a, b), max(a, b) + 1))
    return out


def _norm(text):
    """'HD 196426', 'hd196426', 'HD_196426' -> 'hd196426'."""
    return re.sub(r"[^a-z0-9+]", "", str(text).lower())


def _named(f, spec):
    """Whether object frame f is the source `spec` names, as written in OBJECT
    (case, spaces, '_' and an A0V mark do not matter; '*' and '?' are wild)."""
    if f.kind != "object" or not f.object:
        return False
    if any(c in spec for c in "*?["):
        return fnmatch.fnmatch(f.object.lower(), spec.lower())
    return _norm(f.object) == _norm(spec) or (_norm(N.star_id(spec)) != "" and
                                              _norm(N.star_id(f.object)) == _norm(N.star_id(spec)))


def match(frames, specs, names=True):
    """
    The frames named by `specs`: each the source's name as written in the
    OBJECT keyword ('HD196426', 'A0V_HD210501', 'HD 210501', 'kks*'), a file
    name or path or its pattern ('*_0151.fits'), or frame numbers ('151-154').
    A name gives every exposure of that source in the folder.
    """
    if not specs:
        return []
    out = []
    for spec in specs:
        nums = _numbers(spec)
        base = os.path.basename(spec)
        hit = [f for f in frames if (nums is not None and f.number in nums)
               or f.name == base or fnmatch.fnmatch(f.name, base)
               or (os.path.isabs(spec) and os.path.abspath(f.path) == os.path.abspath(spec))]
        if not hit and names and nums is None:
            hit = [f for f in frames if _named(f, spec)]
        if not hit:
            known = sorted({f.object for f in frames if f.kind == "object" and f.object})
            raise ValueError(f"Nothing in the folder is called '{spec}' (OBJECT), nor matches it as a "
                             f"file name or frame number. Sources here: {', '.join(known) or 'none'}. "
                             "'tsr list' shows them all.")
        out += [f for f in hit if f not in out]
    return out


def read_folder(raw):
    """Every frame of a folder, its kind found from its header."""
    frames = []
    for p in sorted(set(glob.glob(os.path.join(raw, "*.fits*")))):
        try:
            f = N.read_frame(p)
        except (OSError, KeyError, ValueError):
            continue
        if f.kind != "ignored":
            f.kind = N.classify(f)
        frames.append(f)
    return frames


def likely_standards(frames, exclude=()):
    """The object frames of the stars the night plan would take as telluric standards."""
    groups = {}
    for f in frames:
        if f.kind == "object" and f not in exclude:
            groups.setdefault(N.star_id(f.object), []).append(f)
    marked = {k for k, g in groups.items() if any(N.A0V_MARK.search(f.object) for f in g)}
    return [f for g in groups.values() if N.is_standard(g, marked) for f in g]


def sources(raw):
    """One row per source in the folder, from the headers: what 'tsr list' prints."""
    frames = read_folder(raw)
    stds = {f.name for f in likely_standards(frames)}
    rows, cal = [], {}
    for f in frames:
        if f.kind in ("flat_on", "flat_off", "arc"):
            cal[f.kind] = cal.get(f.kind, 0) + 1
            continue
        if f.kind != "object":
            continue
        if rows and rows[-1]["object"] == f.object:
            r = rows[-1]
        else:
            r = dict(object=f.object, role="standard" if f.name in stds else "target", frames=[],
                     exptime=f.exptime, airmass=[], start=f.time)
            rows.append(r)
        r["frames"].append(f.number)
        r["airmass"].append(f.airmass)
    return rows, cal, len(frames)


def list_sources(raw):
    rows, cal, n = sources(raw)
    print(f"{os.path.abspath(raw)}: {n} frames; flats {cal.get('flat_on', 0)} on, "
          f"{cal.get('flat_off', 0)} off; arcs {cal.get('arc', 0)}\n")
    print(f"{'OBJECT':30s} {'looks like':10s} {'n':>3s}  {'frames':12s} {'exp s':>6s} {'airmass':>7s}  UT start")
    for r in rows:
        fr = r["frames"]
        span = f"{min(fr)}-{max(fr)}" if len(fr) > 1 else str(fr[0])
        print(f"{r['object'][:30]:30s} {r['role']:10s} {len(fr):3d}  {span:12s} {r['exptime']:6.0f} "
              f"{np.mean(r['airmass']):7.2f}  {r['start'][11:19]}")
    print("\ntsr quick --target NAME --standard NAME   (names as in OBJECT; the standard is chosen "
          "for you when not given)")


def stage(raw, out, targets=(), standards=(), arcs=(), flats=()):
    """
    A folder of links to the frames to reduce (out/quick/raw): the named
    targets and standards with every flat and arc of RAW, or the named ones.
    With nothing named, RAW itself is used. Returns (folder, target frame
    names, standard frame names).
    """
    if not (targets or standards or arcs or flats):
        return raw, set(), set()
    frames = read_folder(raw)
    tg, sd = match(frames, targets), match(frames, standards)
    cal = match(frames, list(arcs) + list(flats)) if (arcs or flats) else \
        [f for f in frames if f.kind in ("flat_on", "flat_off", "arc")]
    if arcs and not flats:
        cal += [f for f in frames if f.kind in ("flat_on", "flat_off") and f not in cal]
    if flats and not arcs:
        cal += [f for f in frames if f.kind == "arc" and f not in cal]
    if not targets:     # standards named alone: every other object is a target
        tg = [f for f in frames if f.kind == "object" and f not in sd]
    elif not standards:     # targets named alone: the night's standards, to choose from
        sd = [f for f in likely_standards(frames, exclude=tg)]
    folder = os.path.join(out, QUICK_DIR, "raw")
    os.makedirs(folder, exist_ok=True)
    keep = {f.name for f in tg + sd + cal}
    for name in os.listdir(folder):
        if name not in keep:
            os.remove(os.path.join(folder, name))
    for f in tg + sd + cal:
        link = os.path.join(folder, f.name)
        if not os.path.lexists(link):
            os.symlink(os.path.abspath(f.path), link)
    return folder, {f.name for f in tg}, ({f.name for f in sd} if standards else set())


OUT_DIR = "tsr_quick"     # inside the night's folder
WORK_DIR = "work"         # the working files, reused from one look to the next
LIVE_DIR = "live"         # the results of --watch, made again with every new frame


def default_out(raw):
    """Where a quick look of RAW is written: a folder inside it (RAW/tsr_quick), or, when RAW
    cannot be written (a data disk), ~/tsr_quick/<RAW name>. Only the files directly in RAW are
    read as frames, so nothing written here is ever taken for one."""
    raw = os.path.abspath(raw)
    inside = os.path.join(raw, OUT_DIR)
    if os.access(raw, os.W_OK) or os.path.isdir(inside) and os.access(inside, os.W_OK):
        return inside
    name = os.path.basename(os.path.normpath(raw)) or "night"
    return os.path.join(os.path.expanduser("~"), "tsr_quick", name)


def work_dir(out):
    return os.path.join(out, WORK_DIR)


def results_dir(out, targets=(), live=False):
    """A new folder for one look's results: OUT/<date>_<time>[_<targets>] (OUT/live for --watch)."""
    if live:
        return os.path.join(out, LIVE_DIR)
    stamp = time.strftime("%Y-%m-%d_%H%M%S")
    names = [re.sub(r"[^A-Za-z0-9+.-]", "", t) for t in targets][:3]
    label = "_".join([stamp] + (["+".join(names) + ("+more" if len(targets) > 3 else "")] if names else []))
    path, k = os.path.join(out, label), 2
    while os.path.exists(path):
        path, k = os.path.join(out, f"{label}_{k}"), k + 1
    return path


def publish(n, rows, res, out):
    """Copy each target's spectra into the results folder, with the settings of the look,
    and point OUT/latest at it."""
    import shutil
    os.makedirs(res, exist_ok=True)
    for r in rows:
        for step in ("merged", "tc", "tellspec", "comb"):
            p = n.path(r["target"], step)
            if os.path.exists(p):
                shutil.copy2(p, os.path.join(res, os.path.basename(p)))
        if r.get("product"):
            r["product"] = os.path.join(res, os.path.basename(r["product"]))
    st = os.path.join(n.out_dir, QUICK_DIR, "settings.json")
    if os.path.exists(st):
        shutil.copy2(st, os.path.join(res, "settings.json"))
    if os.path.basename(res) != LIVE_DIR:
        link, tmp = os.path.join(out, "latest"), os.path.join(out, ".latest")
        if os.path.lexists(tmp):
            os.remove(tmp)
        os.symlink(os.path.basename(res), tmp)
        os.replace(tmp, link)


# ------------------------------------------------------------- the plan

def _parse_bv(items):
    """['7.74,7.73', 'HIP2731=8.73,8.57'] -> {None: (7.74, 7.73), 'HIP2731': (8.73, 8.57)}."""
    out = {}
    for it in items or ():
        name, _, val = it.rpartition("=")
        b, v = (float(x) for x in val.split(","))
        out[N.star_id(name) if name else None] = (b, v)
    return out


def _parse_named(items, conv=float):
    """['2', 'HD191533=2.5'] -> {None: 2.0, 'HD191533': 2.5}: a value for every source, or for one."""
    out = {}
    for it in items or ():
        name, _, val = str(it).rpartition("=")
        out[name or None] = conv(val)
    return out


def _bg(text):
    """'5,4' -> (5.0, 4.0): where the background starts and how wide it is (arcsec)."""
    a, b = (float(x) for x in text.split(","))
    return a, b


def find_seqs(n, spec):
    """The plan's sequences that `spec` names: frame numbers ('163-166'), a sequence name as the plan
    writes it ('A0V_HIP2731_1': one visit), or an OBJECT name (every visit of that source)."""
    nums = _numbers(spec)
    if nums is not None:
        num = lambda f: int(re.search(r"(\d+)\.fits", f).group(1))       # noqa: E731
        return [s for s in n.sequences if any(num(f) in nums for f in s.frames)]
    exact = [s for s in n.sequences if s.name.lower() == spec.lower()]
    if exact:
        return exact
    hit = [s for s in n.sequences if _norm(s.object) == _norm(spec) or _norm(s.name) == _norm(spec)
           or (_norm(N.star_id(spec)) and _norm(N.star_id(s.object)) == _norm(N.star_id(spec)))]
    if not hit:
        raise ValueError(f"Nothing in the plan is called '{spec}'. Sequences: "
                         f"{', '.join(s.name for s in n.sequences)}.")
    return hit


def pair(n, pairs):
    """Give targets the standard named for them: ['HD196426=A0V_HD210501', '235-238=HIP7202'].
    When the standard is named by its OBJECT and was observed more than once, the visit is chosen
    as usual (nearest in airmass and time)."""
    for p in pairs or ():
        t, _, sname = p.partition("=")
        if not sname:
            raise ValueError(f"--pair takes TARGET=STANDARD, not '{p}'.")
        targets = [s for s in find_seqs(n, t) if s.role == "science"] or find_seqs(n, t)
        cands = find_seqs(n, sname)
        for c in cands:
            if c.role != "standard":
                c.role, c.source = "standard", "point"
        for s in targets:
            s.role = "science"
            best = cands[0] if len(cands) == 1 else N.choose_standard(s, cands)[0]
            s.standard = best.name
            s.notes = [x for x in s.notes if "standard" not in x.lower()] + [f"standard {best.name} given with --pair"]


def settle(n, per):
    """Settings given for one source (NAME=value) go in its plan; per: field -> {name or None: value}."""
    for fieldname, vals in (per or {}).items():
        for name, v in vals.items():
            if name is None:
                continue
            for s in find_seqs(n, name):
                s.settings = {**(s.settings or {}), fieldname: v}


def plan(raw, out, targets=(), standards=(), arcs=(), flats=(), bv=(), lookup=True, progress=None,
         bv_file=None, pairs=(), per=None):
    """The night's plan for a quick look, saved as out/night.json."""
    say = progress or (lambda *_: None)
    folder, tnames, snames = stage(raw, out, targets, standards, arcs, flats)
    given = _parse_bv(bv)
    listed = N.read_standards(bv_file) if bv_file else {}
    listed.update({k: dict(B=b, V=v, sptype="A0V", simbad="") for k, (b, v) in given.items() if k})
    n = N.organize(folder, out, lookup=lookup, progress=say, standards=listed)
    if snames or tnames:    # the frames named decide the roles
        for s in n.sequences:
            is_std = any(f in snames for f in s.frames)
            if is_std and s.role != "standard":
                s.role, s.source = "standard", "point"
                s.notes.append("a standard because its frames were named as one")
            elif not is_std and s.role == "standard" and any(f in tnames for f in s.frames):
                s.role = "science"
                s.notes.append("a target because its frames were named as one")
        stds = [s for s in n.sequences if s.role == "standard"]
        for s in n.sequences:
            if s.role == "science" and stds:
                best, note = N.choose_standard(s, stds)
                s.standard = best.name
                s.notes = [x for x in s.notes if "standard" not in x.lower() or "named" in x] + ([note] if note else [])
            if lookup and s.role == "standard" and not np.isfinite(s.bmag):
                r = N.lookup_standard(s.object)
                if isinstance(r, dict):
                    s.bmag, s.vmag, s.sptype = r["B"], r["V"], r["sptype"]
    pair(n, pairs)
    settle(n, per)
    if tnames and not snames:   # the standards were offered to choose from: keep those chosen
        used = {s.standard for s in n.sequences if s.role == "science"}
        n.sequences = [s for s in n.sequences if s.role == "science" or s.name in used]
    for s in n.sequences:
        if s.role != "standard":
            continue
        if lookup and not np.isfinite(s.bmag):
            r = N.lookup_standard(s.object)
            if isinstance(r, dict):
                s.bmag, s.vmag, s.sptype = r["B"], r["V"], r["sptype"]
        val = given.get(N.star_id(s.object), given.get(None))
        if val:
            s.bmag, s.vmag = val
            s.notes = [x for x in s.notes if "B and V" not in x]
        if not (np.isfinite(s.bmag) and np.isfinite(s.vmag)):
            s.bmag, s.vmag = RELATIVE_BV
            s.notes = [x for x in s.notes if "B and V" not in x]
            s.notes.append("B and V unknown: corrected with B = V (an unreddened A0 V), so the "
                           "shape is right and the flux level only relative. Give them with --bv.")
    n.save()
    return n


# ------------------------------------------------------------- the reduction

def options(water=None, extra=None, per=None):
    """The quick look's Options: the defaults, the scale region 'auto', and what was given (a value
    given without a NAME= is for every source)."""
    o = Options(scale_range="auto", tell_power=water)
    for k, v in (extra or {}).items():
        setattr(o, k, v)
    for k, vals in (per or {}).items():
        if None in vals:
            setattr(o, k, vals[None])
    return o


def changed(n, opts):
    """Whether the settings differ from those of the last look in this folder (then every product
    is made again); the settings are kept in OUT/quick/settings.json."""
    from dataclasses import asdict
    now = json.loads(json.dumps(dict(options=asdict(opts), sequences={
        s.name: dict(standard=s.standard, settings=s.settings,
                     bv=[float(x) if np.isfinite(x) else None for x in (s.bmag, s.vmag)]) for s in n.sequences}),
        default=str))
    path = os.path.join(n.out_dir, QUICK_DIR, "settings.json")
    before = None
    if os.path.exists(path):
        with open(path) as fh:
            before = json.load(fh)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(now, fh, indent=1)
    if before is None:
        return False
    if before.get("options") != now["options"]:
        return True
    old = before.get("sequences", {})
    return any(name in old and old[name] != v for name, v in now["sequences"].items())


def stale(old, new):
    """Targets (and standards) whose frames changed since the last look, and the targets that use them."""
    if old is None:
        return set()
    before = {s.name: tuple(s.frames) for s in old.sequences}
    changed = {s.name for s in new.sequences if before.get(s.name) not in (None, tuple(s.frames))}
    changed |= {s.name for s in new.sequences if s.standard in changed
                or (s.name in before and s.standard != next(x.standard for x in old.sequences if x.name == s.name))}
    return changed


def forget(n, names):
    """Remove what was made from the frames of `names` after the extraction (their spectra stay)."""
    for name in names:
        for step in ("comb", "tc", "tellspec", "tc_modVega", "merged", "clean"):
            p = n.path(name, step)
            if os.path.exists(p):
                os.remove(p)


def reduce(n, opts, merge=True, progress=None, force=False):
    steps = ("flat", "wavecal", "extract", "combine", "telluric") + (("merge",) if merge else ())
    r = Reducer(n, opts, progress=progress, force=force)
    r.run(steps=steps)
    return r


# ------------------------------------------------------------- the look

def _log(n, name):
    p = n.path(name, "log", "json")
    if os.path.exists(p):
        with open(p) as fh:
            return json.load(fh)
    return {}


def _snr(path):
    from astropy.io import fits
    d = fits.getdata(path).astype(float)
    vals = []
    for k in range(d.shape[0]):
        f, e = d[k, 1], d[k, 2]
        z = np.isfinite(f) & np.isfinite(e) & (e > 0)
        if z.sum() > 50:
            vals.append(np.nanmedian(f[z] / e[z]))
    return float(np.nanmax(vals)) if vals else np.nan


def summary(n, r):
    """One row per target: what to look at before leaving the telescope."""
    rows = []
    for s in n.sequences:
        if s.role != "science":
            continue
        log = _log(n, s.name)
        row = dict(target=s.name, frames=len(s.frames), standard=s.standard or "-", flags=[], notes=[])
        if s.standard:
            st = n.seq(s.standard)
            row["dX"] = s.airmass - st.airmass
            row["dt"] = (st.mjd - s.mjd) * 1440
            if abs(row["dX"]) > 0.1:
                row["flags"].append(f"standard {abs(row['dX']):.2f} away in airmass")
            if abs(row["dt"]) > 60:
                row["flags"].append(f"standard {abs(row['dt']):.0f} min away")
            if st.bmag == RELATIVE_BV[0] and st.vmag == RELATIVE_BV[1]:
                row["flags"].append("relative flux (B, V unknown)")
            slog = _log(n, s.standard)
            sp = (slog.get("combine") or {}).get("colour_spread") or {}
            if sp and max(sp.values()) > (r.o.flag_colour or 1e9):
                row["flags"].append(f"standard's exposures differ in colour by {max(sp.values()):.0f}%")
        sp = (log.get("combine") or {}).get("colour_spread") or {}
        row["colour"] = max(sp.values()) if sp else np.nan
        if sp and max(sp.values()) > (r.o.flag_colour or 1e9):
            row["flags"].append(f"exposures differ in colour by {max(sp.values()):.0f}%")
        comb = n.path(s.name, "comb")
        row["snr"] = _snr(comb) if os.path.exists(comb) else np.nan
        for step in ("combine", "telluric"):
            row["notes"] += (log.get(step) or {}).get("notes", [])
        row["notes"] += s.notes
        if s.name in r.failures:
            step, msg = r.failures[s.name]
            row["flags"].append(f"FAILED at {step}: {msg}")
        row["product"] = next((n.path(s.name, k) for k in ("merged", "tc", "comb")
                               if os.path.exists(n.path(s.name, k))), None)
        rows.append(row)
    return rows


def picture(n, row, path):
    """The spectrum of one target: merged, else telluric corrected, else combined."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.io import fits
    from triplespec_reducer.instrument import read_atran
    aw, at = read_atran(3500)
    d = fits.getdata(row["product"]).astype(float)
    if d.ndim == 2:
        d = d[None]
    fig, ax = plt.subplots(figsize=(10, 3.6))
    for k in range(d.shape[0]):
        w, f = d[k, 0], d[k, 1].copy()
        f[np.interp(w, aw, at) < 0.3] = np.nan
        ax.plot(w, f, color="#1f1f1f", lw=0.5)
    ax.set_xlabel("Wavelength (um)")
    kind = os.path.basename(row["product"]).rsplit("_", 1)[-1].split(".")[0]
    ax.set_ylabel({"merged": "flux (merged)", "tc": "flux (telluric corrected)",
                   "comb": "counts (not telluric corrected)"}.get(kind, "flux"))
    vals = np.concatenate([x[1][np.isfinite(x[1])] for x in d])
    if vals.size:
        ax.set_ylim(0, np.nanpercentile(vals, 99.5) * 1.15)
    ax.set_title(f"{row['target']}  -  standard {row['standard']}", loc="left", fontsize=10)
    if row["flags"]:
        ax.text(0.99, 0.97, "\n".join(row["flags"]), transform=ax.transAxes, ha="right", va="top",
                fontsize=8, color="#b3261e")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def report(n, rows, raw=None, qd=None):
    qd = qd or os.path.join(n.out_dir, QUICK_DIR)
    os.makedirs(qd, exist_ok=True)
    lines = ["# Quick look", "", f"Raw: `{raw or n.raw_dir}`  ", f"Made: {time.strftime('%Y-%m-%d %H:%M:%S')}", "",
             "| target | frames | standard | dX | dt (min) | S/N | colour spread % | flags |",
             "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        if r["product"]:
            try:
                picture(n, r, os.path.join(qd, f"{r['target']}.png"))
            except Exception as e:          # noqa: BLE001 - a picture must not stop the look
                r["flags"].append(f"no picture: {e}")
        f = lambda v, fmt: "-" if v is None or not np.isfinite(v) else format(v, fmt)   # noqa: E731
        lines.append(f"| {r['target']} | {r['frames']} | {r['standard']} | {f(r.get('dX'), '+.2f')} | "
                     f"{f(r.get('dt'), '+.0f')} | {f(r['snr'], '.0f')} | {f(r['colour'], '.1f')} | "
                     f"{'; '.join(r['flags']) or 'ok'} |")
    lines += ["", "## Notes", ""]
    for r in rows:
        if r["notes"]:
            lines.append(f"**{r['target']}**")
            lines += [f"- {x}" for x in dict.fromkeys(r["notes"])]
            lines.append("")
    path = os.path.join(qd, "summary.md")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def show(rows, path):
    print()
    print(f"{'target':28s} {'standard':20s} {'dX':>6s} {'dt':>6s} {'S/N':>6s} {'colour%':>8s}  flags")
    for r in rows:
        dx = r.get("dX")
        dt = r.get("dt")
        print(f"{r['target']:28s} {r['standard']:20s} "
              f"{'' if dx is None else format(dx, '+.2f'):>6s} {'' if dt is None else format(dt, '+.0f'):>6s} "
              f"{'' if not np.isfinite(r['snr']) else format(r['snr'], '.0f'):>6s} "
              f"{'' if not np.isfinite(r['colour']) else format(r['colour'], '.1f'):>8s}  "
              f"{'; '.join(r['flags']) or 'ok'}")
    print(f"\nsummary and pictures: {path} and {os.path.dirname(path)}/")


def look(raw, out, targets=(), standards=(), arcs=(), flats=(), bv=(), lookup=True, water=None,
         merge=True, extra=None, progress=None, previous=None, bv_file=None, pairs=(), per=None, live=False):
    """
    Plan, reduce and summarise once. The working files are in OUT/work (kept, so the next look
    is faster; made again when the settings change); the results, in a new folder
    OUT/<date>_<time>_<targets> (OUT/live with live=True), with OUT/latest pointing at it.
    Returns (night, rows, summary path).
    """
    n = plan(raw, work_dir(out), targets, standards, arcs, flats, bv, lookup, progress, bv_file=bv_file,
             pairs=pairs, per=per)
    forget(n, stale(previous, n))
    opts = options(water, extra, per)
    r = reduce(n, opts, merge, progress, force=changed(n, opts))
    rows = summary(n, r)
    named = [s.name for s in n.sequences if s.role == "science"] if targets else ()
    res = results_dir(out, named, live)
    publish(n, rows, res, out)
    return n, rows, report(n, rows, raw=os.path.abspath(raw), qd=res)


def watch(raw, out, interval=60, **kw):
    """look() again whenever the raw folder gains or loses frames; stop with Ctrl-C."""
    seen, prev = None, None
    path = os.path.join(work_dir(out), "night.json")
    if os.path.exists(path):
        prev = N.Night.load(path)
    try:
        while True:
            now = sorted(os.listdir(raw))
            if now != seen:
                seen = now
                n, rows, p = look(raw, out, previous=prev, live=True, **kw)
                show(rows, p)
                prev = n
                print(f"\nwatching {raw} (every {interval} s; Ctrl-C to stop)", flush=True)
            time.sleep(interval)
    except KeyboardInterrupt:
        print("stopped")
