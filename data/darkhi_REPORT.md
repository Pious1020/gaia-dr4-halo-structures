# Dark matter hunt: report of 24 December 2026, updated 12:15 CST

## Outcome
No dark object is confirmed. There is no confirmed starless halo and no dark clump. The Gaia DR4 part of the hunt found structures of old stars in the outer Milky Way instead. Two streams (L, S) and one group (Q) have no earlier report that we could find. Four compact systems (A, B, C, D) look like faint halo satellites; B, C and D are already listed by others as candidate open clusters.
All of these are candidates: none has follow-up spectra. SIMBAD was still down at noon and ADS is closed to scripts, so "no earlier report" is incomplete. Nothing was published or sent.
Six lanes of the original plan were not finished (last section), so the hunt as a whole is NOT yet inconclusive or complete.

## Star structures (Gaia DR4)
| | What | Where | Distance | Main evidence | Earlier report |
|---|---|---|---|---|---|
| L | stream of RR Lyrae, probably a disrupted dwarf galaxy | RA 289 Dec +29 to RA 270 Dec +13 (Lyra to Hercules), about 23 deg | 87 to 46 kpc | 36 RR Lyrae on one orbit, brightness scatter 0.06 to 0.09 mag; Pan-STARRS shows it independently (24 on the track, about 7 expected); velocity predicted first, then 3 giants within 9 km/s (chance 1 to 3 percent, see below) | none found |
| S | thin stream | Dec -44.0, RA 192 to 204 (Centaurus) | 14 to 18 kpc | 97 stars against 15.4 (agent, G < 20.5); 54 against 16.4 with stars the search never used; 9 to 11 blue horizontal-branch stars | none found |
| Q | group or stream of RR Lyrae | RA 327.4 Dec -7.1 to RA 328.5 Dec -2.8, perhaps to Dec +6 (Aquarius) | about 94 to 100 kpc | 9 stars against 0.07 (score 13.7, best control 8.7); Pan-STARRS: 4 on the line, 1 in twelve other strips | none found, thin check |
| A | faint satellite | RA 322.94 Dec +75.344 (Cepheus) | about 59 kpc | fit 85 against at most 24 scrambled; 0 of 210 control fields come close | none found |
| B | faint satellite or globular cluster | RA 124.352 Dec -50.981 (Vela) | about 47 kpc, uncertain | fit 101 against at most 21 | CCATS_2923, candidate open cluster |
| C | faint dwarf galaxy | RA 311.840 Dec +26.457 (Vulpecula) | about 95 kpc | fit 100 against at most 23; 3 RR Lyrae | CCATS_825, candidate open cluster at 16 to 63 kpc |
| D | faint satellite | RA 131.608 Dec -54.032 (Vela) | about 65 kpc | 3 RR Lyrae within 12 arcmin; giants with the same motion, fit 57 against 23 | CCATS_2992, candidate open cluster at 13 to 33 kpc |

CCATS = arXiv 2612.39517, 23 December 2026. Its authors say the "open cluster" labels of new objects are preliminary. Of its 4,156 new objects only C and D have two matching RR Lyrae.

Strongest arguments against:
- L: the velocity support is only about 2 sigma. My first figure of 0.8 percent was too good: scout 1 gets 1.4 to 3.0 percent with my cuts and 3.4 percent (2 of 6 stars) with one strict motion cut for all. No excess of ordinary giants or blue horizontal-branch stars is seen (field too crowded to expect one); one of the 3 stars (4496726137808467584) matches the motion poorly, and one published catalogue (Huson 2025, from the same Gaia spectra) gives all three [Fe/H] about -1.2 and gravities of ordinary giants, not the -2.0 and very low gravity expected in L; if that is right they are nearer foreground giants. Treat the velocity as untested. Orbit without the pull of the Large Magellanic Cloud.
- S: velocities do not confirm it yet: two bright stars in its core have +53 and -11 km/s, so at least one is an outsider; distance 14 to 18 kpc depending on the method.
- Q: probably real, not certain, and it may be the western edge of the known broad Pisces cloud (Belokurov 2019, arXiv 1904.07909). For it: its stars move along their own line to within 5 deg. Few stars, close to the faint limit; motions too uncertain to prove that they move together.
- A: weakest of the four. In the simplest test (fainter stars, 107 places tried) chance alone gives 0.2 such places. One possible RR Lyrae, 3 percent by chance.
- B: heavy dust (E(B-V) 0.76), no RR Lyrae.

Independent verdicts (scout 1, swarm/killA/REPORT.md, own queries and code, 210 control fields, none under p 1e-3): S, L, B, C real; Q, A, D probably real.

Controls: the blind searches recovered Virgo IV, Draco III, Price-Whelan 1, Achelous, ATLAS, Tucana III, Elqui, Bootes III, Orphan and about 100 known dwarfs and clusters. They missed Hercules II, Piscis Austrinus I and Chamaeleon IV. Virgo IV was found by us before we saw its paper of 9 December, so it is not ours.

## Dark clumps in front of the Magellanic Clouds: null
Whole-field search for point-like clumps, thresholds from three scrambled fields per Cloud, frozen before real data (swarm/lens/PREREG.md). Strongest real place 29.9 (LMC, threshold 37.85) and 25.5 (SMC, 31.53). Limits at 95 percent if all dark matter had one mass: at most 1.71 at 1e5 Suns (no limit), 1.01 at 3e5 (no limit), 0.68 at 1e6, 0.58 at 3e6 and 1e7, 0.98 at 1e8. Earlier recipe: 6.3 at 1e5, 3.3 at 1e6, 1.7 at 1e7. Catch test: 256 of 257 detectable planted lenses recovered blind, no false place. The rival claim of 0.21 at 1e5 is not reproduced. Extended clumps (1 pc and larger): old limits stand, no real gain.

## Starless gas clouds (FASHI DR2): no confirmed case
- 213 further clouds (v over 150 km/s, W50 up to 50) checked by eye. Cloud-9 and J1351+0039, the two published cases, came back unasked.
- Isolated and without a visible galaxy: 20260132160, 20260127913, 20260142409, 20260024262, 20260010551, 20260111424, 20260137767. None confirmed by a second telescope. Best: 20260132160 (Arecibo GALFA 3.1 sigma; missing from ALFALFA, which lists 14 of 16 comparable clouds).
- 20260079515, 20260124291, 20260128248 are 10 to 12 arcmin wide: ordinary high-velocity clouds.
- J1351+0039: no smooth round galaxy at the radio position down to about g 21.7 (95 percent), published limit 20.7.
- Not measured: a completeness for compact host galaxies. The frozen detector misses them.

## Not finished
relhic (expected number of starless halos; its model misses its own Cloud-9 benchmark), north and south (gas without stars at 500 to 12,000 km/s), audit of published dark galaxies, resolved gas maps, dents in known lenses. Also: WALLABY maps of 20260132160 (public, but need a free CASDA login that only the user can make).

## What would settle the finds
- L: velocities of its RR Lyrae and giants (Keck/DEIMOS, MMT/Binospec); expected about -296 km/s at RA 285.6 and -328 km/s at RA 276.8.
- S: 2dF/AAOmega on the horizontal-branch stars and giants (swarm/killB/S_targets.csv).
- Q: spectra of the 9 RR Lyrae; deep imaging around RA 328 Dec -5.
- A, B, C, D: velocities of about 10 stars each and deep imaging (target lists in swarm/killB/).

## Files
Notebook notes.md. Lens swarm/lens/final*. Satellites swarm/dwarfs/. Streams swarm/dwarfs/stream.py, swarm/dwarfs/lines/, swarm/dwarfs/rrl/ (orbit.py, rvtest.py, ps1.py, L_members.csv). Clouds swarm/lowvel/lead/, swarm/radio/. Independent checks by agents swarm/killA/LOG.md, swarm/killB/REPORT.md.
