# Every step: what runs on its own, what needs you

A reduction has eight steps. Each one has defaults that work for a normal night, so
**Reduce everything** (or `tsr reduce`, or `tsr quick` at the telescope) runs them all without
a question. What the defaults cannot do is judge the result. The table says, step by step,
what the program decides, what it tells you, and when a person should step in.

Legend: **auto**, the step needs nothing; **check**, look at what it reports; **you**, a
decision the data cannot make.

| step | runs on its own | look at | step in when |
|---|---|---|---|
| 1. Night | **auto** | the plan table and its notes | a role, pairing or standard is wrong; SIMBAD was not reached (type B and V, or give a list of standards) |
| 2. Flat | **auto** | the lamps-on/off note; five orders found | the flat lamps were off or saturated |
| 3. Wavelengths | **auto** | the fit's rms in the log | no long exposure or arcs near in time; a line list error |
| 4. Extraction | **auto** for stars; **check** for faint or extended sources | the profiles; pairs left out | apertures not on the source; an extended source needs its own apertures and background |
| 5. Combining | **auto**; **check** the notes | scale factors; exposures whose colour departs | an exposure unlike the others: leave it out |
| 6. Telluric | **auto**; **check** the notes | residual H I lines; residual water lines; the standard's airmass and time | the standard is far in airmass or time; it is not a true A0 V star; the H I lines need rescaling |
| 7. Merging | **auto** | the joins between orders | orders disagree in level; noisy order edges to trim |
| 8. Cleaning | optional | — | you want the spectrum smoothed |

## 1. Night

**What runs.** Every frame's header is read. Flats, arcs and targets are told apart; the nods
are paired; each target gets a wavelength solution and a telluric standard; the standards' B
and V come from your list of standards or from SIMBAD (see [B and V](../gui/quick.md#the-standards-b-and-v-with-or-without-the-internet)). The rules are in [How the night is organized](../gui/automation.md).

**What you see.** The plan, with a note for every choice that was not obvious: a frame left out
because it repeats its neighbour's position, a standard more than 0.1 airmass away, a star
whose SIMBAD type is not A0 V.

**Step in** when a name misleads the rules (a bright science star taken as a standard, or the
reverse), when the standard chosen is not the one you meant, or when B and V are missing.

## 2. Flat

**What runs.** The lamps-on and lamps-off flats are combined and subtracted, the orders are
found and the flat is normalised, as Spextool does.

**Step in** only if the check of lamps-on against lamps-off levels warns: lamps not lit, or
saturated.

## 3. Wavelengths

**What runs.** A target of 60 s or longer is calibrated on its own sky (OH) lines; short
exposures (standards, bright stars) take the solution of a long target observed within the
hour, or else the hollow-cathode arcs.

**Step in** when there is no long exposure within the hour and no arcs: choose the solution by
hand on the Wavelengths step.

## 4. Extraction

**What runs.** For each pair, the spatial profile is built and the apertures put on its peaks;
the spectrum is traced and extracted (optimal extraction by default), with the background
fitted beside each aperture.

**Look at** the profiles. A pair whose aperture falls off the slit is left out, with Spextool's
own message, and the others go on.

**Step in** for faint targets, whose peaks may not stand out, and for extended sources, whose
apertures and background regions are a scientific choice. A target and its standard must be
extracted with the same settings, or their flux will not compare; the telluric step warns when
they differ.

## 5. Combining

**What runs.** The spectra are scaled to a common level, measured over the middle 80% of the
scale order (`scale_range="auto"`: over its longest stretch clear of telluric absorption), and
combined with a robust weighted mean.

**Look at** two notes:

* an exposure that needed a scale far from the others' (a cloud, a guiding loss);
* an exposure **whose colour departs** from the others' (`flag_colour`, 10%). How much light passes a
  narrow slit depends on the wavelength, the seeing and the guiding, so exposures taken a
  minute apart can differ in slope by several per cent. Every exposure's departure, per order, is
  in the log.

**Step in** by leaving such an exposure out: on the Combine step, or with `prune` (Spextool's
*Prune*), or let `drop_colour` leave out those beyond a limit (not in Spextool). With all
exposures equally affected, nothing in the reduction can recover the true slope.

## 6. Telluric correction

**What runs.** The A0 V standard is compared with the model of Vega: the kernel is found on
Paδ (order 6), the Vega model is shifted to the standard's velocity and reddened and scaled to
its B and V, and the telluric spectrum is the ratio. It is shifted onto each order of the
target (the shift is measured on a stretch of telluric lines found from the ATRAN model) and
divides the target.

**Look at** the notes and the corrected spectrum:

* **The standard's airmass and time.** The atmosphere's absorption changes with both. Vacca,
  Cushing & Rayner (2003, PASP 115, 389), whose method this is, report good corrections with
  differences up to 0.1 airmass and 30–60 min only on "particularly dry and stable nights";
  "for typical conditions, good telluric corrections require closer matches". The program warns
  above 0.1.
* **Residual H I lines.** The Vega model's lines are set to the standard's by the kernel; where
  a line is left in the corrected spectrum, its depth needs rescaling (*Scale Lines*;
  `scale_lines="auto"` estimates each clear line).
* **Residual telluric lines** at the edges of the water bands (1.11–1.16, 1.35–1.45, 1.8–1.95 µm)
  when the standard was at another airmass. `tell_power` (not in Spextool) raises the telluric
  absorption to a power, by the airmass ratio or fitted per order, which removes much of it;
  water vapour that changed between the two observations it cannot follow.

**Step in** when the standard is far in airmass or time (choose another, if the night has one);
when the standard is not a true A0 V star (use *Other standard*, `basic_standards`, with its own
temperature, as a standard of another colour bends every target corrected with it); and when
residual lines remain.

## 7. Merging

**What runs.** The orders are joined into one spectrum, starting from order 3, as Spextool's
*xmergeorders* does; where two orders overlap their points are averaged with their weights.

**Look at** the joins. Two orders that disagree in level show a step; the cause is usually in the
exposures (step 5) or the standard (step 6).

**Step in** to scale an order (`merge_scales`) or trim a noisy edge (`merge_trims`).

## 8. Cleaning

Optional: a Savitzky–Golay or Gaussian smoothing to a chosen resolution (*xcleanspec*).

## At the telescope

What decides the quality most is taken at the telescope, not in the reduction:

* an A0 V standard **close in airmass (within 0.1) and in time** to each target, nearer still on
  a humid night, and with a signal-to-noise of 100 or more (Vacca et al. 2003);
* **several exposures** of every target and standard, so a deviant one can be left out;
* `tsr quick` during the night tells you, target by target, whether the standard is close
  enough and whether the exposures agree. See [Quick look](../gui/quick.md).
