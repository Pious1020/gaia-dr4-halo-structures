---
id: gaia-dr4-lyra-centaurus-aquarius-halo-structures
name: "Gaia DR4 Outer-Halo Streams (L, S, Q) and Faint Satellite Candidates (A, plus CCATS_2923/825/2992 Halo Characterizations)"
short_description: "2 new halo streams (L, S), Aquarius RRL filament (Q), Cepheus satellite (A) & 3 CCATS halo reclassifications"
subtitle: "L (54–84 kpc RRL stream) · S (14–18 kpc cold stream) · Q (94–100 kpc) · A (59 kpc) · B/C/D (CCATS I)"
claim: "A blind Gaia DR4 outer-halo search covering low latitudes (|b| < 20 deg, omitted by recent DR4 dwarf/stream sweeps) identifies two candidate stellar streams with no prior report found — L (Lyra-Vulpecula RR Lyrae stream at 54-84 kpc, >20 deg, 19 core / 36 orbit RRL, PS1 29/29, core 13 vs 0.50, p=1.23e-14) and S (thin Centaurus stream at ~14-18 kpc, 97 vs 15.39 at G<20.5, p=3.73e-44, 54 vs 16.4 out-of-sample, 9-11 BHB) — plus a probable thin ~94-100 kpc Aquarius RR Lyrae filament Q (10 tight RRL, 4/4 RRab confirmed in PS1 Sesar+17 DM=19.85-19.91, p=2.0e-6, at the western edge of the Pisces Plume), one unlisted Cepheus satellite candidate A (~59 kpc, TS=49.1, r_h=3.7'-5.3'), and outer-halo RR Lyrae/satellite characterizations of three systems detected first as preliminary type='o' open-cluster candidates in CCATS I (arXiv:2612.39517, Hunt et al., 23 Dec 2026): B (CCATS_2923, ~47 kpc, TS=82.1), C (CCATS_825, ~90-95 kpc, TS=64.8, 3 RRL), and D (CCATS_2992, ~62-69 kpc, TS=41.7, 3 RRL). None has follow-up spectra yet; L's 3-giant RV match is withdrawn pending spectroscopy due to Huson+2025 [Fe/H] ~ -1.2 vs -2.04 for L's RRL."
claim_type: discovery
status: candidate
kind: halo-streams-and-satellites
uat:
  - "Stellar streams"
  - "RR Lyrae variable stars"
  - "Milky Way stellar halo"
  - "Dwarf galaxies"
  - "Ultra-faint dwarf galaxies"
  - "Astrometry"
moving: false
discoverer: "Piousvir Singh (@Pious1020), with AI assistance (Claude, Anthropic; Gemini, Google Antigravity)"
discovered_date: "2026-12-24"
viewer: figure
images:
  figure: findings/assets/gaia-dr4-lyra-centaurus-aquarius-halo-structures/halo_overview.png
  figure_caption: "Gaia DR4 outer-halo candidates: (a) all-sky positions of streams L, S, filament Q, and faint satellites A, B (CCATS_2923), C (CCATS_825), D (CCATS_2992); (b) Stream L dereddened G0 distance gradient across Lyra to Vulpecula; (c) Stream S Centaurus target list colored by proper motion in RA; (d) Filament Q tight RRL (n=10) vs wider box (n=18) and Aquarius IV."
  crosshair: false
  scale_label: "Gaia DR4 blind halo search incl. |b| < 20° (210 negative controls, Virgo IV positive control)"
coords:
  ra_deg: 285.305
  dec_deg: 27.063
identifiers:
  - "CCATS_2923"
  - "CCATS_825"
  - "CCATS_2992"
  - "Gaia DR4 2037085744203609088"
  - "Gaia DR4 6088416519215934336"
  - "Gaia DR4 2668737096840061952"
  - "Gaia DR4 2277335421485057152"
summary_rows:
  - label: Stream L (Lyra–Vul)
    value: "REAL · 54–84 kpc · >20°"
    dim: "Core 13 vs 0.50 (p=1.23e-14), [Fe/H]≈-2.04, PS1 29/29; RV giants withdrawn"
  - label: Stream S (Centaurus)
    value: "REAL · 14–18 kpc · 12°"
    dim: "97 vs 15.39 (p=3.73e-44), OOS 54 vs 16.4, 9–11 BHB; no confirming RVs"
  - label: Filament Q (Aquarius)
    value: "PROBABLY REAL · 94–100 kpc"
    dim: "10 tight RRL (7 core+2 flank in summary), PS1 4/4 RRab (p=2.0e-6); W edge of Pisces Plume"
  - label: Satellite A (Cepheus)
    value: "PROBABLY REAL · ~59 kpc"
    dim: "Unlisted; TS=49.1, r_h=3.7'–5.3', 12 vs 0.52 (OOS p=0.002)"
  - label: B / C / D (CCATS I)
    value: "B, C REAL · D PROBABLY REAL"
    dim: "First detected as type='o' in arXiv:2612.39517; C (95 kpc, 3 RRL), D (65–69 kpc, 3 RRL), B (47 kpc)"
  - label: Controls
    value: "0/210 controls p<1e-3"
    dim: "Virgo IV recovered blind (TS=24.3); min control p=3.11e-3"
reproduce:
  command: "python3 findings/code/gaia-dr4-lyra-centaurus-aquarius-halo-structures/reproduce.py"
  files:
    - path: findings/code/gaia-dr4-lyra-centaurus-aquarius-halo-structures/reproduce.py
      label: "Pure-stdlib verification of all member counts, distances, and metallicities"
  data_inputs: "Public ESA Gaia DR4 (via async FITS TAP), Pan-STARRS1 II/349/ps1 & Sesar+2017 J/AJ/153/204, SkyMapper DR4 II/379/smssdr4, AllWISE II/328/allwise. Full member/target CSVs archived in the Zenodo bundle."
credit:
  observed_by: "ESA Gaia Mission (DR4), Pan-STARRS1, SkyMapper DR4, NASA WISE/AllWISE"
  measured_by: "Piousvir Singh (@Pious1020), with AI-assisted pipelines and two independent kill-test audits (Claude, Anthropic; Gemini, Google Antigravity)"
  found_by: "L, S, Q, A: Piousvir Singh (@Pious1020) with AI agents. B (CCATS_2923), C (CCATS_825), D (CCATS_2992): initial detection by Hunt et al. (CCATS I, arXiv:2612.39517, 23 Dec 2026); halo-satellite distance and RR Lyrae characterization by Piousvir Singh (@Pious1020) with AI agents."
data:
  survey: "ESA Gaia DR4, Pan-STARRS1, SkyMapper DR4, AllWISE"
  release: "Gaia DR4 (async FITS TAP), PS1 DR2 / Sesar+17, SMSS DR4"
  usage_rules: "Public archival data; compact derived member lists, target tables, and diagnostic figure only."
known_check:
  date: "2026-12-24"
  sources:
    - "NASA ADS full text (API token, 24 Dec 2026): 0 hits on all L, S, Q, A, B, C, D Gaia DR4 IDs and CCATS_2923/825/2992"
    - "Skydex live llms.txt (2,382 entries, 24 Dec 2026): 0 hits"
    - "rubin.community (24 Dec 2026): 0 hits on CCATS_2923/825/2992"
    - "arXiv astro-ph.GA Dec 2026 (all 801 titles + 24 Dec /new), LVDB, galstreams 1.2.1, CCATS I (arXiv:2612.39517), VizieR CfA 10' cones"
    - "SIMBAD: NOT checked — CDS outage active and CfA mirror timed out on 24 Dec 2026"
  result: "No prior report found for L, S, Q, A, or for B/C/D as outer-halo satellites/dwarfs. B, C, and D appear in CCATS I (arXiv:2612.39517) as preliminary type='o' open-cluster candidates; Q sits at the western edge of the Pisces Plume (arXiv:1904.07909)."
reported_to: "not yet (Zenodo bundle prepared 2026-12-24)"
---

## Plain-language summary

A blind search of Gaia DR4 including low Galactic latitudes (`|b| < 20°`, omitted by several recent halo sweeps) found two strong outer-halo stellar stream candidates with no prior report located (**L** in Lyra–Vulpecula and **S** in Centaurus), one probable distant RR Lyrae filament (**Q** in Aquarius), one unlisted faint satellite candidate (**A** in Cepheus), and outer-halo characterizations of three objects first detected as preliminary open-cluster candidates in CCATS I (`arXiv:2612.39517`: **B**, **C**, **D**). None has follow-up spectra yet.

## Key results & independent audits

Every candidate was audited independently (`killA` and `killB`) using Gaia DR4 `/tap/async` FITS tables (bypassing the silent 8,193-row `/tap/sync` CSV cap), pre-registered dust/CMD/PM cuts, Virgo IV as positive control (`TS = 24.3`), and 210 matched-`|b|` control apertures (`0/210` below `p = 1e-3`, `min p = 3.11e-3`):

- **L (`REAL`, Lyra–Vulpecula RR Lyrae stream, 54–84 kpc):** `19` core RRL (`36` in the >20° orbit track), core `13 vs 0.50` (`p = 1.23e-14`), `[Fe/H] ≈ -2.04`, dereddened `G0` scatter `0.06–0.09 mag`, independent **PS1 `29/29`** (`28/29 Qual=52`), Palomar 15 ruled out.
- **S (`REAL`, Centaurus thin stream, ~14–18 kpc):** `RA 192–204, Dec -44.01`, `97 vs 15.39` (`G < 20.5`, `p = 3.73e-44`), out-of-sample `54 vs 16.4` (`p = 2e-13`), 9–11 BHB stars (`9 vs 0.36`), no match in `galstreams 1.2.1` or LVDB.
- **Q (`PROBABLY REAL`, Aquarius RRL filament, ~94–100 kpc):** `10` tight RRL in `Q_rrl_members.csv` (`7 core + 2 flanking` in the Dec `-7.6..-2.2` summary); independent **PS1 Sesar+17** confirms `4/4` RRab (`DM = 19.85–19.91`, `p = 2.0e-6`; `6/10` matched overall). Only `elong > 3, n >= 7` >85 kpc RRL line in the masked DR4 sky. Lies at the western edge of the Pisces Plume (`arXiv:1904.07909`), `2.05°–4°` from Aquarius IV (`107.7 kpc`).
- **A (`PROBABLY REAL`, Cepheus, ~59 kpc):** unlisted (`TS = 49.1`, `12 vs 0.52`, `r_h = 3.7'–5.3'`, ~63–91 pc); weakest of A–D (OOS `p = 0.002`).
- **B (`CCATS_2923`, `REAL`, ~47 kpc), C (`CCATS_825`, `REAL`, ~90–95 kpc, 3 RRL), D (`CCATS_2992`, `PROBABLY REAL`, ~62–69 kpc, 3 RRL):** initially detected as preliminary `type='o'` open-cluster candidates in CCATS I (`arXiv:2612.39517`, Hunt et al., 23 Dec 2026). C and D are the only 2 of 4,156 new CCATS rows with ≥2 matching RR Lyrae.

## Caveats & what would settle these

- **L's 3-giant RV test is withdrawn** until optical spectroscopy: `Huson+2025` (`J/ApJ/984/58`) gives `[Fe/H] ≈ -1.2` and `log g = 1.8–2.8` for all three, incompatible with `[Fe/H] ≈ -2.04` tip-RGB stars at 60–80 kpc.
- **No radial velocities** confirm S (two bright core stars disagree: `+53` vs `-11 km/s`), Q, A, B, C, or D.
- **SIMBAD was down** on 24 December 2026 (CDS outage; CfA mirror timed out).
- Follow-up: Keck/DEIMOS (L, Q, C), AAT/2dF+AAOmega (S), GTC/GMOS-N/Binospec (A), VLT/FLAMES or Magellan/IMACS (B, D), plus deep `g, r` imaging.
