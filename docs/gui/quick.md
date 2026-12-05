# Quick look at the telescope

`tsr quick` reduces a night, or the frames you name, without a question, and writes a picture
of every spectrum and a summary of what to look at. It is meant for the telescope computer:
to see during the night whether the data are good, and whether a target needs another
standard or more exposures. The careful reduction comes later, with the interface or
`tsr reduce`.

## At the telescope, in the night's folder

```bash
cd /data/2023-10-29          # the folder the instrument writes the night into
tsr list                     # what is in it, read from the headers
tsr quick                    # reduce everything taken so far
tsr quick --target HD196426  # one source, by its OBJECT name; its standard is chosen
tsr quick --target HD196426 --standard HD210501
tsr quick --watch            # again whenever new frames arrive (Ctrl-C stops)
```

`tsr list` prints one line per source, as written in the OBJECT keyword, with what it looks
like (target or standard), the number of exposures, their frame numbers, exposure time,
airmass and start time, and the counts of flats and arcs:

```text
OBJECT                         looks like   n  frames        exp s airmass  UT start
HD196426                       target       4  151-154           6    1.32  00:40:21
A0V_HD210501                   standard     4  163-166           8    1.51  01:03:46
```

A name takes **every exposure of that source in the folder**, whatever the file names.
Case, spaces, `_` and an `A0V` mark do not matter (`hd 196426`, `HD210501` for
`A0V_HD210501`), and `*` is a wildcard (`--target 'kks*'`). Flats and arcs are taken from the
folder. With a target named and no standard, the standard is chosen from the night's as for a
whole night: near on the sky, within 0.1 airmass and nearest in time, or else nearest in
airmass; only the chosen one is reduced.

## Commands

```text
tsr list [RAW]                            the sources in RAW (default: this folder)
tsr quick [RAW] [OUT]                     the whole night, planned automatically
tsr quick [RAW] --target NAME --standard NAME [--bv B,V]
tsr quick [RAW] --watch                   again whenever new frames arrive (Ctrl-C stops)

      --target NAME ...          the target: its OBJECT name, or frames
      --standard NAME ...        its A0 V standard: OBJECT name, or frames (default: chosen)
      --arcs FRAMES ...          arcs (default: the hollow-cathode arcs in RAW)
      --flats FRAMES ...         flats, lamps on and off (default: those in RAW)
      --bv [STAR=]B,V ...        the standard's B and V (instead of SIMBAD)
      --bv-file FILE             your list of standards' B and V (instead of SIMBAD)
      --no-simbad                do not look standards up
      --water auto|airmass       raise the telluric lines to a power (not in Spextool)
      --pair TARGET=STANDARD ... the standard for a target (a visit: A0V_HIP2731_1; or frames)
      --leave-out FRAMES ...     exposures not to combine (still the sky of their pair)
      --aperture [NAME=]ARCSEC   aperture radius (1.0)
      --psf-radius [NAME=]ARCSEC PSF radius (2.2)
      --bg [NAME=]START,WIDTH    background start and width, arcsec (2.5,5)
      --scale-order [NAME=]N     the order the exposures are scaled on (5)
      --brightest                scale the exposures to the brightest one (not in Spextool)
      --drop-faint PERCENT       leave out exposures fainter than the brightest by more
      --no-merge                 stop after the telluric step
      --options FILE.json        any Options fields
      --interval SECONDS         how often --watch looks (60)
```

`RAW` and `OUT`, when given, come before the options: an option such as `--target` takes every
word after it, so `tsr quick --target HD196426 /data/night` would read `/data/night` as a target.

Instead of a name, frames can be given as file names, patterns or frame numbers:

```bash
tsr quick /data/2023-10-29                                    # everything
tsr quick /data/2023-10-29 --target 151-154 --standard 163-166 --bv 7.74,7.73
tsr quick /data/2023-10-29 --target '*HD196426*' --standard '*HD210501*'
tsr quick /data/2023-10-29 --bv HIP102633=5.62,5.64 HD210501=7.74,7.73 --no-simbad
tsr quick /data/2023-10-29 --bv-file ~/standards.txt
```

`RAW` defaults to the folder you are in. `OUT` defaults to a folder inside it, `RAW/tsr_quick`,
or `~/tsr_quick/<RAW name>` when `RAW` cannot be written (a read-only data disk). With frames
named, only they and the night's calibrations are reduced; with standards named and no targets,
every other object is a target. The raw frames are never changed: named frames are linked
from `OUT/work/quick/raw/`.

## What it writes

Every look gets a new folder of its own, so a second look at the same source never overwrites
the first, and nothing it writes is ever read back as a frame: only the files directly in `RAW`
are read, and a reduced spectrum copied into `RAW` is recognised as one and left out.

```text
RAW/tsr_quick/2023-10-30_0142_HD196426/   one look: its results
    summary.md                one row per target, then every note
    <target>.png              its spectrum: merged, else telluric corrected, else combined
    <target>_merged.fits, <target>_tc.fits, <target>_tellspec.fits, <target>_comb.fits
    settings.json             the settings it was made with
RAW/tsr_quick/latest          points at the newest look
RAW/tsr_quick/live/           the results of --watch, made again with every new frame
RAW/tsr_quick/work/           the working files (plan, calibrations, extractions), kept so the
                              next look is faster; made again when the settings change
```

The summary, also printed:

```text
target      standard        dX    dt   S/N  colour%  flags
HD196426    A0V_HD210501  -0.19   +23   369      6.5  standard 0.19 away in airmass; standard's
                                                     exposures differ in colour by 13%; ...
```

| column | meaning |
|---|---|
| dX, dt | target minus standard airmass; minutes from target to standard |
| S/N | the median signal-to-noise of the combined spectrum, in its best order |
| colour % | the largest departure of one exposure's colour from the others' (see [Every step](../start/workflow.md#5-combining)) |
| flags | standard more than 0.1 airmass or 60 min away; exposures (the target's or the standard's) that differ in colour by more than 10%; relative flux; a step that failed |

## What it does differently

It is `tsr organize` followed by `tsr reduce`, with three changes for speed and for a night
without network:

* the scale region is the clear stretch of the scale order (`scale_range="auto"`);
* a standard whose B and V are not known is still used, with B = V: the shape of the spectrum
  is right, the flux level only relative, and the summary says so;
* frames can be chosen on the command line.

With `--watch` it looks at `RAW` every minute; when frames arrive, it plans again and redoes
only what they change: the extractions it has already made are kept, and the targets whose
frames (or whose standard's) changed are combined and corrected again.

## The standards' B and V, with or without the internet

Nothing in a reduction needs the internet except one optional thing: the B and V magnitudes
of the telluric standards, which set the absolute flux level. They come, in this order, from:

1. **`--bv`** on the command line;
2. **your list of standards** (`--bv-file`, or *List of standards* on the Night step of the
   interface), a text file with one star per line:

   ```text
   # star        B      V     type (optional)
   HD210501     7.74   7.73   A0V
   HIP102633    5.62   5.64
   ```

3. **SIMBAD**, for every star not given (turned off with `--no-simbad`, or the box on the
   Night step). A star found once is remembered in `~/.triplespec_reducer/simbad.json`, and
   found again without the internet.

A standard whose B and V are found nowhere is still used, with B = V: the telluric
correction and the shape of the spectrum are right, the flux is only relative, and the
summary says so. For a telescope computer without the internet, keep a list of the
semester's standards, or run one night while it is online.

## Matching a detailed reduction

Left alone, the quick look chooses for itself. Its spectral shapes then agree with a careful
reduction within 2–3%, but the flux level can differ by tens of per cent, because the level is
set by the standard: a different standard, another visit of it, other exposures of the target,
or a wider extraction move it. Each choice can be given, and a quick look given the same
choices as a detailed reduction gives its spectrum. A value is for every source, or for one
as `NAME=value` (`NAME` as in OBJECT, a sequence name such as `A0V_HIP2731_1`, or frames):

```bash
tsr quick --target HD196426 235-238 HD191533 \
    --pair HD196426=163-166 HD191533=A0V_HIP102633_1 \
    --bg 5,4 HD191533=7,3 A0V_HIP102633_1=7,3 \
    --aperture HD191533=2 A0V_HIP102633_1=2 --psf-radius HD191533=4 A0V_HIP102633_1=4 \
    --scale-order HD196426=4 --arcs '*ARC_2_*' --bv HD210501=7.74,7.73
```

| what moves the level | option |
|---|---|
| the standard, or which visit of it | `--pair TARGET=STANDARD` |
| the target's exposures | `--target` with frames (`235-238`), or `--leave-out 152` for one inside a pair |
| the extraction (light inside the PSF radius) | `--aperture`, `--psf-radius`, `--bg` |
| the standard's B and V | `--bv`, `--bv-file` |
| the order the exposures are scaled on | `--scale-order` |

Light lost at the slit (seeing, guiding, thin cloud) only ever lowers an exposure, and an
exposure that lost light lowers the level of its target, or raises that of every target
corrected with it when it is a standard's. Two options act on it (neither is in Spextool):
`--brightest` scales a target's or standard's exposures to its brightest one instead of their
median, and `--drop-faint 20` leaves out exposures more than 20% fainter than the brightest.
The combine step's log keeps every exposure's level against the brightest (`levels`).

## How long it takes

On the reference machine (16 processes), one target and its standard of four pairs each,
from the raw frames (flat and arcs included): 1 min 45 s. A whole night of 25 targets and 7
standards (130 frames, seven wavelength solutions, every target merged): 7 min 40 s.
