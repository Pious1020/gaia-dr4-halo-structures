# Gaia DR4 Outer-Halo Streams (`L`, `S`, `Q`) and Faint Satellite Candidates (`A`, `B`, `C`, `D`)

**Status:** unrefereed candidates (24 December 2026). None has follow-up spectroscopy yet.

This archive contains member/target tables, verification reports, plotting/analysis scripts, and overview figure for seven outer-halo stellar structures found in a blind Gaia DR4 search (`|b| > 4°`, including the low-latitude band `|b| < 20°` skipped by several published searches), audited independently by two agents (`killA`, `killB`) against Virgo IV, 210 matched-`|b|` control apertures, Pan-STARRS1 (`II/349/ps1`, Sesar+17), and SkyMapper DR4 (`II/379/smssdr4`).

## Summary

| ID | Type | Position (ICRS) | Distance | Key evidence | `killA` verdict | Prior listing |
|---|---|---|---|---|---|---|
| **L** | RR Lyrae stream (Lyra–Vulpecula) | RA `289/+29` → `270/+13` (>20°) | `54–84 kpc` | Core `13 vs 0.50` (`p=1.23e-14`); 27+2 ridge RRL (`G0` scatter `0.06–0.09 mag`, `[Fe/H] ≈ -2.04`); **PS1 `29/29`** (`28/29 Qual=52`) | **REAL** | None found |
| **S** | Cold thin stream (Centaurus) | RA `192–204`, Dec `-44.01` | `~14–18 kpc` | `97 vs 15.39` (`p=3.73e-44`, `G<20.5`); `54 vs 16.4` out-of-sample; 9–11 BHB stars (`9 vs 0.36`) | **REAL** | None found |
| **Q** | Thin RR Lyrae filament (Aquarius) | RA `327.4/-7.1` → `328.5/-2.8` (to `+4.97`) | `~94–100 kpc` | Core `6 vs 0.40` (`p=4.04e-6`); **PS1 Sesar+17 `4/4` RRab** (`DM=19.85–19.91`, `p=2.0e-6`; `6/10` total in `killB`); only `elong>3, n>=7` >85 kpc RRL line in masked DR4 sky | **PROBABLY REAL** | None found as stream/group (sits at W edge of Pisces Plume, `1904.07909`; `2.05°–4°` from Aquarius IV) |
| **A** | Faint halo satellite (Cepheus) | RA `322.940`, Dec `+75.344` (`b=+17.2°`) | `~59 kpc` | `r<5.3'`: `12 vs 0.52` (`p=2.21e-12`); Plummer `TS=49.1` (`r_h=3.7'–5.3'`, ~63–91 pc); 0/210 controls `<1e-3` | **PROBABLY REAL** | None found (unlisted; weakest of A–D: OOS `p=0.002`) |
| **B** | Faint satellite / extended GC (Vela) | RA `124.352`, Dec `-50.981` (`b=-8.6°`) | `~47 kpc` | `r<4.8'`: `16 vs 0.58` (`p=2.75e-17`); Plummer `TS=82.1` (`r_h=2.2'–2.4'`, ~30–33 pc); `E(B-V)=0.76` | **REAL** | **Detected first as `CCATS_2923`** (`type='o'`, `arXiv:2612.39517`, Hunt+ 23 Dec 2026) |
| **C** | Faint dwarf galaxy candidate (Vulpecula) | RA `311.840`, Dec `+26.457` (`b=-10.5°`) | `~90–95 kpc` | `r<2.9'`: `12 vs 0.68` (`p=1.61e-11`); Plummer `TS=64.8` (`r_h=1.8'–2.9'`, ~47–80 pc); **3 DR4 RRL**; PS1 BHB `8 vs 1.2` | **REAL** | **Detected first as `CCATS_825`** (`type='o'`, `arXiv:2612.39517`, Hunt+ 23 Dec 2026) |
| **D** | Faint halo satellite (Vela) | RA `131.608`, Dec `-54.032` (`b=-6.8°`) | `~62–69 kpc` | `r<9.0'`: `17 vs 2.55` (`p=7.93e-9`); Plummer `TS=41.7` (`r_h=5.38'`, ~97–108 pc); **3 DR4 RRL** within `11.7'` | **PROBABLY REAL** | **Detected first as `CCATS_2992`** (`type='o'`, `arXiv:2612.39517`, Hunt+ 23 Dec 2026) |

**Credit note:** **B, C, and D were detected first** as preliminary `type='o'` open-cluster candidates in CCATS I (`arXiv:2612.39517`, Hunt et al., 23 December 2026, Zenodo `25562149`). Detection credit belongs to Hunt et al.; what is new here is their outer-halo distance calibration, RR Lyrae associations (C and D are the only 2 of 4,156 new CCATS rows with ≥2 matching RR Lyrae), and halo-satellite characterization.

## Important Caveats & Count Reconciliation
- **L's 3-giant RV test is withdrawn as evidence** until optical spectroscopy: although 3 DR4 RV giants (`L_3giants_dr4.csv`) sit near the RRL orbit prediction (~2σ), `Huson+2025` (`J/ApJ/984/58`, XP+RVS) gives `[Fe/H] ≈ -1.2` and `log g = 1.8–2.8`, incompatible with `[Fe/H] ≈ -2.04` tip-RGB stars at 60–80 kpc.
- **L member counts:** `L_rrl_members.csv` has **19** tight core RRL (8.3° Lyra ridge); `L_orbit36_members.csv` has **36** RRL spanning >20° (used for orbit integration).
- **Q member counts:** `darkhi_REPORT.md` summarizes **9** stars in the core/flanking strip (`7 core + 2 flanking`); `Q_rrl_members.csv` holds **10** tight RRL (8 RRab + 2 RRc, including `2696316731114652160` at Dec `+4.97°`); `Q_box_rrl.csv` holds **18** faint RRL in the wider box.
- **S velocities:** no confirming RVs yet; two bright core stars disagree (`+53.0 ± 3.7` vs `-11.0 ± 11.9 km/s`).
- **D member table:** `D_rrl_members.csv` contains the 3 matching Gaia DR4 RR Lyrae; full RGB member list and `M_V` are not yet extracted.
- **Unchecked databases:** **SIMBAD was down** on 24 December 2026 (CDS cybersecurity outage; CfA mirror timed out). Prior-claim checks cleared **NASA ADS full text** (24 Dec 2026, 0 hits on all IDs), **Skydex** live `llms.txt` (2,382 entries, 24 Dec 2026, 0 hits), **`rubin.community`** (24 Dec 2026, 0 hits), and all 801 December 2026 `astro-ph.GA` titles.

## Reproducing Summary Checks
```sh
python3 skydex/reproduce.py
```
Uses only the Python standard library on the CSVs in `data/`.

## AI Assistance
Analysis, verification audits, and packaging were performed with AI agents (Claude, Anthropic; Gemini, Google Antigravity) under the author's direction using public astronomical archives (ESA Gaia DR4, Pan-STARRS1, SkyMapper DR4, AllWISE).
