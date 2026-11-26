# SilicaGuard — Codex handoff

English standalone HTML/JavaScript engineering calculator for desiccant sizing for powered-off electronics in a non-hermetic aluminum enclosure during multimodal transport and storage.

## Starting point
Use index.html (copy of SilicaGuard_EN_PDF_Help_Engineering.html). Archived snapshots are in versions/; exact historical commit dates are not established. Reference files are in references/ and earlier calculation artifacts in legacy/. These are for local review, not automatic public publication.

## Requirements and decisions from discussion
- User-entered adsorption capacity; do not silently override. Desi Pak is bentonite, not silica gel. Compare MIL-D-3464 and DIN 55473 separately, not as mandatory minimums.
- Air exchange assumption requested: 0.1 enclosure volumes/day. Current app default may still be zero; verify before changing. Clarify whether pressure breathing is additional to this exchange.
- Account for temperature, humidity, pressure, thermal lag, condensation, re-evaporation, adsorption kinetics, finite capacity and desorption. Conservative assumptions must be justified, not merely asserted.
- English UI and Help, properly formatted equations, units, citations, PDF report. User wants data from 20–30 manufacturers and full software QC without physical experiments; these are unfinished.
- Example discussed: 0.5 x 0.5 x 0.25 m, initial 40 C/100% RH, target 40%, 2 days at 40 C/100%, then 60 days at 35 C/60%; reserve factor 2; capacity 10% or 15% discussed, not universal.

## Known limitations to verify against source
Current model reportedly uses Magnus vapor pressure, idealized pressure equalization, hourly air mixing and instantaneous irreversible drying to target. It does not establish actual transient RH or condensation safety; thermal lag, kinetics, finite capacity and desorption are not implemented in the latest model as previously reviewed. The engineering Help was expanded without changing calculation code. Full browser and engineering validation remain incomplete. Do not claim certification or validated conservative performance.

## Next tasks for Codex
1. Inspect all source snapshots and identify differences; preserve originals. Establish Git history from available snapshots without fabricating dates or missing commits.
2. Audit formulas, units, numerical edge cases, default inputs, mass conservation and pressure/air exchange interpretation. Report findings before changing calculation logic; obtain user agreement for model changes.
3. Add reproducible tests and changelog, improve Help only with verified references. Keep UI in English.
4. Create GitHub repository SilicaGuard under user's authorized account if available; confirm public visibility and review files before publishing. Publish only approved application files via GitHub Pages; do not automatically publish reference PDFs or legacy documents. Verify live URL and browser behavior. If permissions unavailable, explain the exact blocker.

This handoff is a reconstruction from available files and discussion, not a complete transcript or original Git history.

## Restored source history

The existing GitHub initial commit was preserved. The imports group available
HTML snapshots by related features. Their order records the reconstruction,
and the commit timestamps record the import. Original dates and ancestry
between snapshots could not be established.

| Snapshot group | Differences visible in source |
| --- | --- |
| Russian calculator and comparison | Basic calculation, followed by a separate interface comparing models |
| Air transport and multimodal | Stage simulation, a fixed air transport variant, multimodal profiles and self-tests |
| Three-method scenarios | Separate open-box, post-flight sealing and 25 °C / 90% RH sealing scenarios |
| English calculator and audit | Standalone interface, then calculation details and stage audit |
| PDF and help | Browser print report and contextual field help |
| Engineering help | Expanded reference text with the same calculation function as the audited English version |

GitHub Pages deploys the root index.html. The archived HTML files are available
under versions/ in Git. Reference and legacy documents are kept in the original
local copy.
