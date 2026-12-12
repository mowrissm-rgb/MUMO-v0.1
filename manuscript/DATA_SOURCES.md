# Where each number in MUMO_1.0_draft.md comes from

All paths are relative to the repository root (branch `fix/pose-hbond-recall`). Protocol text: `validation/PROTOCOL.md`; summary of results: `validation/RESULTS.md`.

| Topic | Run folder(s) under `validation/runs/` | Protocol |
|---|---|---|
| Quill, Scout, Nexus, Fate, Compass | `quill/`, `scout/`, `nexus/`, `fate/`, `compass/` | v0.1 to v0.5 |
| Flux and Flux held-out | `flux/`, `fluxheldout/` | v0.6, v1.3 |
| Atlas Ramachandran, identity, pocket | `atlas/`, `pocketheldout/20261030T173148Z` | v0.7, v1.4 |
| Pose docking | `pose/` | v0.7 |
| Pose ligand choice and redock (fail) | `poseheldout/20261208T132125Z` | v1.7 |
| Pose ligand choice after cofactor rule | `poseligandchoice/20261211T143836Z` (the folder `20261211T143808Z` is the first attempt, which crashed on a manifest key name before scoring) | v1.8 |
| Pose interactions, held-out | `interactions/`, `interactionsheldout/` | v0.9, v1.5 |
| Helix and species filter | `helix/`, `helixspecies/20261108T005438Z` | v0.10 to v1.0, v1.6 |
| Orbit, Anchor | `orbit/`, `anchor/` | v0.8, v1.1 |
| Routing, specialist split | `routing/` | v1.2 |
| Pharmacophore held-out (negative) | `pharmacophoreheldout/20261211T143008Z` (copy of the package's own run) | v2.0 |

Figures: `manuscript/figures/make_figures.py` holds the counts it plots (copied from RESULTS.md and the summaries above); the only calculation in it is the Wilson interval.

Note: the protocol-tag to workflow mapping above for v0.x to v1.2 is approximate and should be confirmed against `PROTOCOL.md` before submission.
