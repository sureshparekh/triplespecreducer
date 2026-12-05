# How the night is organized

The IDL tool asks for frame numbers, prefixes, which star goes with which target and where the
apertures are. Here those inputs are proposed from the headers and the data. The rules are
below; every result is in `night.json` and the Night table, and every one can be changed.
None of them alters a computation — they only choose what the IDL user would type.

## Frames

| kind | rule |
|---|---|
| lamps-on flat | `OBSTYPE` Dflat and `OBJECT` DFLAT_ON, with the most common file prefix (a lone lamps-on frame under another prefix, `SPEC_141Tau_0001` in the test night, is set aside) |
| lamps-off flat | `OBJECT` DFLAT_OFF |
| arc | `OBSTYPE` Calibration and `OBJECT` arc, with the CuHeAr hollow-cathode lamp lit (below) |
| object | `OBSTYPE` Object |
| ignored | anything else; and any file whose header `FILENAME` is not its own name — a renamed copy or a difference image made at the telescope (`t20-21.fits`) |

A quick-look check compares the lamps-on and lamps-off levels, as the tutorial does by eye.

**Arcs.** TS4's arc line list is that of the CuHeAr hollow-cathode lamp, and XSPEXTOOL takes
the median of every arc frame it is given, subtracting nothing. Arc sets are usually taken
as five frames with the lamp on and five with it off, under one `OBJECT` name, and a night
may also hold arcs of another lamp. When the headers name the lamp (`COMPLAMP`), only the
hollow-cathode frames with the lamp lit are used; lamp-off frames and other lamps' (Hg-Ar)
are set aside with a note. On the SO-SMARTY night of 2023-10-29, a median over all twenty arc
frames moves the wavelengths by up to 0.4 pixel, and over the ten hollow-cathode frames (five
of them dark) by up to 0.06 pixel from the lit frames alone, whose solution fits its lines
more closely (0.025–0.037 pixel against 0.027–0.056).

## Targets, nods and pairs

Consecutive object frames with one `OBJECT` form a target. Their pointings (`RA`, `DEC`) are
grouped (2″ tolerance):

* **All within the slit length (38″) of each other**: an along-slit nod — a point source,
  star or cluster alike. Each frame is assigned to the nearer of the two positions used most
  (pointing jitter of a couple of arcseconds does not make a third position). Frames are
  paired in time order; a frame that repeats its successor's position is left out with a
  note (the tutorial leaves out frame 432 this way), and a last frame without a partner is left out
  too: an **A-B-A** sequence gives one pair, as the IDL tool, which takes only an even number
  of frames, cannot do better without using a frame twice. The pattern is read from the pairs
  themselves: **ABBA** when every second pair is B−A, **ABAB** when all are A−B, **A-B** when
  neither. *ABBA to ABAB* is applied to ABBA sequences only, and a sequence whose pairs do not
  alternate regularly is never combined into one image (its pairs would cancel); it is
  extracted pair by pair.
* **Some farther than the slit**: those are **sky** — an extended source. Each object frame is
  paired with the sky frame nearest in time, so a sky frame can serve two object frames
  (433−434 and 435−434 in the tutorial).
* **A second object pointing** (an offset along a galaxy): its frames become their own target,
  `<name>_pos2`, so two places are not averaged together.

**Standards.** When a night marks its telluric stars in their names (`A0V_HIP102633`), those
stars are the standards, under any of their names (`HIP2731` and `A0V_HIP2731` are one star),
and everything else is science — bright science stars with exposures of a few seconds
included. On a night with no such mark, standards are targets whose names start HD, HIP, HR,
BD, SAO, TYC, … or whose exposures are 30 s or shorter. Their B and V magnitudes and spectral
type come from SIMBAD, looked up under the star's catalogue name (the mark removed) on the
Strasbourg server and then its Harvard mirror, and cached in
`~/.triplespec_reducer/simbad.json`; a note says whether SIMBAD could not be reached or does
not know the star, and when the type is not A0 V.

## Calibrations

* **Wavelength**: a science target of exposures ≥ 60 s is calibrated on its own OH lines; a
  second pointing uses its parent's; any other target (a standard, a bright star of a few
  seconds) uses the solution of the long-exposure target nearest in time, if it was taken
  within the hour, and otherwise the arcs.
* **Telluric standard**: the standards within 30° of the target on the sky are preferred
  (all of them, if none is that close), since one far away looks through other air. Among
  them, those within 0.1 airmass (xtellcor warns beyond that), the nearest in time; if none
  is that close, the nearest in airmass, with a note; a standard more than 30° away is noted
  too. Any other standard can
  be chosen in the table or on the Telluric step; a
  standard that is not an A0 V star can be used through *Other standard* (xtellcor_basic),
  and a telluric spectrum written before through *Telluric file* (xtellcor_finish).

## Inputs chosen during the reduction

| IDL asks for | chosen here | recorded in |
|---|---|---|
| extended-source aperture position | the profile peak (one peak found automatically), per pair, to 0.1″ | `<source>_log.json` → extract |
| continuum windows and line region for the kernel | 0.990–0.997 and 1.013–1.020 µm around Paδ 0.997–1.013 µm, degree 3 | → telluric |
| the region for each order's shift | the 0.03 µm stretch with the most ATRAN structure that is nowhere below 20 % transmission; the next one if the best shift falls at the edge of the ±1.5 pixel search | → telluric.shifts |
| merge scale factors | 1, as in the tutorial | → merge |
| combine-scale order | 5 | → combine |

## A target's own settings

The IDL tool sets up every extraction, combination and correction anew, so one target can be
extracted with a wider PSF radius, or scaled on another order, than the rest. Here the
settings on each step's page are the night's, and ticking **Only for this target** before
running a step keeps what you changed for that target alone: it is stored in the plan
(`night.json`, the target's `settings`) and used again by *Reduce everything*; *Clear*
forgets it. A target and its standard should be extracted alike, since the flux of an
optimal extraction depends on the PSF radius: when the settings that decide the flux differ
between the two, the telluric step says so and records it in the log.

`<source>_log.json` also flags what deserves a look — a spectrum that needed a scale factor
far from the others, an order whose shift could not be found.
