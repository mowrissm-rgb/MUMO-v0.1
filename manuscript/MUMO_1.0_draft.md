# MUMO 1.0: a chat-first multi-agent drug-discovery platform, validated against independent checks with pre-registered floors

**Authors:** [AUTHOR LIST TO BE SUPPLIED]  
**Affiliations:** [TO BE SUPPLIED]  
**Corresponding author:** [TO BE SUPPLIED]  
**Target journal:** [TO BE DECIDED]  
**Draft status:** first full draft, 2026-12-12. Every number is taken from `validation/RESULTS.md` and the run folders listed in `manuscript/DATA_SOURCES.md`. Items in [square brackets] are for the authors to fill.

---

## Abstract

**Background.** Drug-discovery software increasingly chains many tools behind a chat interface. Such platforms are rarely tested as wholes, and published accounts seldom say where they fail.

**Results.** We describe MUMO, a chat-driven platform that routes a request to one of eleven workflows (target discovery, ligand retrieval, structure preparation, docking, molecular dynamics, quantum orbitals, ADMET, metabolism, interaction networks, sequence similarity and reporting), each wrapping an established tool. We tested every workflow against an independent comparator or ground truth, using protocols that were written, frozen and git-tagged before the run they govern, with pass floors fixed in advance. Errors were counted as failures and nothing was dropped. Of the workflow tests, most passed their floors: report fields reproduced exactly (1,179 of 1,179), STRING, ChEMBL and Open Targets retrieval matched independent queries, BLAST hit lists matched an independent search, and Ramachandran classes agreed with wwPDB validation reports for all 8,838 residues. Validation also found and fixed 17 listed defects, each with a regression test. Four tests remain failed. Blind pocket detection found the ligand site within 4 Å in 13 of 40 held-out complexes (33%; floor 50%). Docking with automatic ligand choice failed a fresh test (right ligand chosen for 9 of 20 complexes; redocked under 2 Å for 1 of 20); a cofactor rule then reached 24 of 30 on a second fresh set, exactly at the 80% floor. Gas-phase molecular-dynamics refinement fails its repeatability criterion, and BLAST paralogue recovery in the default 25-hit list misses its floor (6 of 9; floor 8). A separate pharmacophore package failed its held-out test (6 of 40 pockets correct; own-ligand AUC 0.499) and is not part of MUMO 1.0.

**Conclusions.** MUMO 1.0 can be trusted for retrieval, bookkeeping and reporting workflows at the level tested. It should not be used for blind pocket finding, for docking without a stated ligand, or for exact molecular-dynamics energies. The protocols, floors, failures and run evidence are public so that a later version can be judged against them.

**Keywords:** multi-agent systems; drug discovery; software validation; pre-registration; molecular docking; reproducibility

---

## 1. Introduction

Chat-based front ends make it easy to string together target lookup, docking, ADMET prediction and reporting. They also make it easy to produce a confident-looking result from a step that quietly failed. The usual evidence offered for such a platform is a worked example. A worked example shows that one path can run; it does not show that the platform returns what the underlying tool returns, that it fails loudly when it cannot answer, or how often its automatic choices are wrong.

MUMO is an education and research platform (not a commercial product) that exposes eleven workflows through one chat window. Most of the workflows wrap an existing tool (AutoDock Vina, xTB, ADMET-AI, STRING, ChEMBL, Open Targets, ProLIF, BLAST+, OpenMM). The scientific claim of this paper is therefore narrow and deliberate: **integration fidelity.** We ask whether MUMO prepares inputs correctly, returns what the tool returns, chooses sensible defaults, and reports its own failures. We do not claim that MUMO improves any wrapped tool, or that its predictions are experimentally true.

Our contribution is a validation record. For each workflow we state the test, the independent comparator, the pass floor and the result, and we report the failures with the same prominence as the passes.

## 2. Methods

### 2.1 The platform

MUMO routes a plain-language request, or an explicit instruction such as "run Orbit on aspirin", to one of eleven workflows (Table 1). A request router (`dispatch.py`) decides which workflow runs; a registry and a resilience layer keep the chat alive if a heavy native component (docking, molecular dynamics, quantum chemistry) crashes. Every entry point works alone (disease only, target only, ligand only, structure only) and in combination. The live service and source code are at [REPOSITORY/URL TO BE CONFIRMED].

**Table 1. The eleven workflows.**

| Workflow | Job | Backed by |
|---|---|---|
| Compass | Disease to evidence-scored targets | Open Targets |
| Scout | Target to known ligands | ChEMBL |
| Atlas | Structure preparation, active-site detection, Ramachandran validation | AlphaFold, UniProt, Top8000/MolProbity contours |
| Pose | Docking, poses, ligand–residue interactions | AutoDock Vina 1.2.5, ProLIF, PLIP (check) |
| Anchor | Gas-phase pose refinement | OpenMM |
| Orbit | HOMO/LUMO energies | GFN2-xTB |
| Fate | ADME, toxicity, drug-likeness | ADMET-AI, RDKit |
| Flux | Biotransformation | Rule-based SMARTS transforms |
| Nexus | Protein–protein interaction networks | STRING |
| Helix | Sequence similarity | BLAST+ 2.17.0, Swiss-Prot |
| Quill | Reports, exports, run evidence | python-docx, Playwright, matplotlib |

### 2.2 Validation design

We followed five rules, all fixed before the first run.

1. **Pre-registered protocols.** For each test the protocol text (question, comparator, checks, floors, counting rules, known limits) was committed and tagged `validation-protocol-vX.Y` before the run. The tags are in the repository.
2. **Floors, not targets.** Each pass criterion is a floor chosen before running. Where the value is a methodological choice, the protocol says so. A pass means the floor was met, not that performance is high.
3. **Errors count as failures; nothing is dropped or replaced.** A complex that crashes counts as a failure in the denominator.
4. **Development and held-out data are kept apart.** Any change made after seeing a result was tested on a new set chosen by a fixed rule and seed. Post-hoc work is labelled and is not pooled with results of record. Results measured on the set a fix was developed on are labelled "development" and are not quoted as accuracy.
5. **Mistakes in the protocol or checks are disclosed.** Five such errors, and the original runs, are kept as dated addenda.

Each run folder holds items, a summary, the environment, the git commit and file hashes. The checks are in `validation/checks/`, the manifests in `validation/manifests/`.

Two tiers were used. Tier A tests that a workflow runs, fails safely and reproduces. Tier B tests agreement with independent ground truth or a comparator (for example PubChem properties, wwPDB validation reports, an independent `blastp` run, PLIP, ChEMBL curated metabolism, QM9 DFT values).

Intervals for proportions are Wilson 95% intervals; bootstrap intervals resample complexes or compounds (2,000 resamples, seed 20261211 unless stated).

### 2.3 Held-out sets

Where a test used crystal structures, held-out complexes were chosen by a fixed RCSB search query, a stated size window and a seed, excluding earlier sets. The selection scripts, the number skipped on the way and the reason are frozen in the manifests.

## 3. Results

An overview of every test is in Table 2. Figure 1 shows the held-out proportions against their floors; Figure 2 shows defects found and fixed.

**Table 2. Summary of workflow validation.** "Pass at floor" means the point estimate equals the floor and the interval spans it.

| Workflow | Tested against | Result | Status |
|---|---|---|---|
| Quill | Run-evidence JSON, 20 drugs + fault injection | 1179/1179 fields match after fix (20/21 items before) | Pass |
| Scout | Independent ChEMBL queries, 10 targets | Target resolution 10/10; ligand lists 10/10 | Pass |
| Nexus | Independent STRING calls, 10 proteins + 1 set | All four checks pass | Pass |
| Fate | PubChem properties, published rule definitions | Four checks pass; ADMET-AI accuracy not tested | Pass (scope-limited) |
| Compass | Ontology, second Open Targets query, ChEMBL phase-4 targets | 9/10, 10/10, 9/10, 3/3 | Pass (one check partly circular) |
| Flux | ChEMBL curated human metabolism, 66 drugs | Recall 0.41; AUC 0.815 (CI 0.777–0.852) | Pass |
| Flux, held-out | 130 unseen drugs (non-human or unspecified species) | Recall 0.342 to 0.442 (+0.100, CI +0.069 to +0.134); AUC 0.839 to 0.794 | Pass (not a human test) |
| Atlas: Ramachandran | wwPDB reports, 23 entries, 8,838 residues | Classes 100% agree; angles 99.69% within 0.2° | Pass |
| Atlas: identity | UniProt | 10/10 accessions; 10/10 AlphaFold sequences | Pass |
| Atlas: blind pocket | 40 held-out complexes | 13/40 = 33% (CI 20–48%); centroid baseline 2/40 | **Fail** (floor 50%) |
| Pose: docking | Native redocking, 11 complexes | 8/11 under 2 Å (73%, CI 43–90%) | Pass (development set) |
| Pose: ligand choice and redock | 20 fresh complexes (v1.7) | Choice 9/20; redock under 2 Å 1/20 | **Fail** |
| Pose: ligand choice after cofactor rule | 30 fresh complexes (v1.8) | 24/30 = 0.80 (CI 0.63–0.90); paths agree 30/30 | Pass at floor |
| Pose: interactions | PLIP 3.0, 11 complexes (dev) and 30 held-out | Held-out H-bond precision 0.67, recall 0.65 | Pass (held-out) |
| Helix | Independent `blastp`, 10 proteins | Identity, lists and order 10/10; paralogues 6/9 | **Fail** (floor 8/9) |
| Helix, species filter | 10 new proteins, human-restricted `blastp` | Filtered list equals independent list 10/10 | Pass |
| Orbit | xTB output; QM9 DFT, 200 molecules | Transcription 20/20; gap r = 0.85 | Pass (large offsets vs DFT) |
| Anchor | Independent RMSD; repeats; native vs decoy, 8 complexes | 7/8 ran; repeat energies differ 0.9–25 kcal/mol | **Fail** (A1, A2, A3) |
| Routing | 73 hand-labelled requests | 48/48, 0/25 false triggers, 12/12 out of scope | Pass |
| Specialist split and outage | Dead and fake servers | All six checks pass at module level | Pass (not wired into the app) |

### 3.1 Workflows that passed

**Retrieval and bookkeeping (Quill, Scout, Nexus, Compass, Helix identity).** The reports reproduced the run-evidence JSON field for field after one defect was fixed (missing values printed as "None" and "nan"). Ligand lists from Scout and interaction networks from Nexus matched independent ChEMBL and STRING queries. Compass matched a second Open Targets query and passed the phase-4 drug-target check (3 of 3), but its Parkinson disease top-10 contains no approved-drug target because the ranking is driven by genetic evidence.

**Fate.** The RDKit property panel matched PubChem, and the rule filters matched their published definitions after we corrected the Ghose filter, which had counted heavy atoms where the original rule counts all atoms including hydrogens (6 of 20 drugs mislabelled before, 0 of 20 after). We did not test the accuracy of the ADMET-AI predictions.

**Flux.** Against ChEMBL curated human metabolism for 66 drugs, recall was 0.41 and the score ranked true metabolites above others with AUC 0.815. Five rules were added from development misses and tested once on 130 unseen drugs from non-human or unspecified-species records: recall rose from 0.342 to 0.442 and top-10 recall from 0.275 to 0.315, while score AUC fell from 0.839 to 0.794 (the new rule weights were set by analogy and are unmeasured). The gain on the development set (0.410 to 0.559) was larger than on held-out data and should not be quoted. All recovered metabolites come from the first step; multi-step pathways were not evaluated.

**Atlas (structure checks).** All residue classes agreed with the wwPDB validation reports, and 99.69% of angles agreed within 0.2°. The 27 residues that differ sit at or beside residues with alternate conformers. For Ser64 in 4DFR the wwPDB report gives conformer A the angles of conformer B, and an independent calculation matches MUMO.

**Pose: docking and interactions.** Redocking of 11 native complexes gave 8 under 2 Å (73%; CI 43–90%), repeatable across runs. One defect was found and fixed here: grid centring and native-redock validation used different ligand-exclusion lists, so 1CX2 was silently skipped (heme) and 2RH1 chose cholesterol (6/11 before, 8/11 after). For interactions, MUMO's first version reported fewer hydrogen bonds than PLIP (recall 0.46) because hydroxyl and amino hydrogens were placed at arbitrary torsions. Orienting them toward nearby acceptors raised recall to 0.63 on the development set. On 30 held-out complexes chosen by a fixed rule (protocol v1.5), recall was 0.65 with the fix against 0.53 without (gain +0.06 to +0.17, bootstrap 95% interval), precision 0.67, any-contact Jaccard 0.49; 25 of 30 ran. Three MUMO failures and two unscorable complexes are disclosed. Two of the three failures were then fixed (negative residue numbers; deposited hydrogens at impossible distances) and the third (an alternate-conformer clash) by keeping the highest-occupancy conformer per residue; these are post-hoc and not pooled. Water bridges are still not reported.

**Orbit.** Orbital energies from xTB were transcribed correctly (20/20) once a Windows decoding defect was fixed (0/20 before). GFN2-xTB energies sit on a different scale from DFT: gaps are 2.07 eV lower, HOMO 4.0 eV lower and LUMO 6.1 eV lower on average than QM9 B3LYP values. The gap tracks DFT (r = 0.85), but its absolute error (2.2 eV) is worse than predicting the mean (1.08 eV), so raw gaps are useful only after calibration.

**Routing and resilience.** The request router handled 48 of 48 request cases with 0 of 25 false triggers and 12 of 12 out-of-scope cases, after four defects were fixed (a lost second workflow in "run Flux and Orbit", a negation ignored, out-of-scope cues matching inside words, and an unowned `analyze` action). The registry, client and referral wording behave correctly in isolation. **The remote-specialist path is not connected to the chat**: a search of `src/` finds no use of the HTTP client by the front door. We changed the README to say so and did not wire it, because a half-wired path would fail silently and cannot be validated without deployed services.

### 3.2 Open failures

**Blind pocket detection (Atlas).** The detector found the ligand site within 4 Å in 5 of 13 complexes on first test and in 13 of 40 (33%; CI 20–48%) on 40 held-out complexes (floor 50%). It is clearly better than the protein centroid (2 of 40), and the docking box contains the ligand centroid in 27 of 40, but blind detection should be treated as a rough starting point. A development comparison of four cavity rankings and eight settings found nothing that added the two required successes, so no default was changed. This matters only when no co-crystal ligand exists, for example for AlphaFold models. P2Rank was not run (Java missing).

**Pose: automatic ligand choice and redocking.** The first fixes for Pose (1CX2, 2RH1) were made after their failure. We re-tested the changed pipeline on 20 fresh complexes, each with a second large hetero group (protocol v1.7). **It failed:** the right ligand was chosen in 9 of 20, and 1 of 20 redocked under 2 Å (Wilson 95% interval 1–24%). All nine wrong choices were a larger nucleotide cofactor (NADP, NDP, ADP, A3P, TMP) that was not in the additive list; heme and polyethylene glycol were handled (7 of 7 chose the drug). Five of six heme complexes redocked at 7–12 Å. A cofactor rule was then added (a list of coenzymes and nucleotides, and a shared picker used by both paths). On the v1.7 complexes, now a development set, choice rose from 9 to 18 of 20; this is **not evidence**. On a second fresh set of 30 complexes (protocol v1.8) the right ligand was chosen in **24 of 30 = 0.80 (CI 0.63–0.90)**, exactly the floor, and the grid-box and validation paths agreed in 30 of 30. Three of the six misses are label ambiguities (glutathione, S-adenosylmethionine, ANP) and three are codes missing from MUMO's lists (MA4, ATR, TYD). The rule fixes the failure it was built for, but the lists remain incomplete and it is not robust to codes it has not seen. Redocking accuracy was not retested after the rule, and heme complexes still redock poorly.

**Helix: paralogues.** Hit lists, values and order matched an independent `blastp` run on the same BLAST+ and database for all ten proteins. Paralogue recovery in the default 25-hit list was 6 of 9 (floor 8), because orthologues from other species crowd out human paralogues (DRD2 misses DRD4; ESR1 misses ESR2; CDK2 misses CDK1 and CDK5). A species filter and a longer list were added and tested on 10 new proteins (protocol v1.6): all five checks passed, but the filter recovered more paralogues than no filter for only two of ten targets (SRC 2 against 0; CA2 2 against 1) and never fewer. The chat front door is not yet wired to the new options.

**Anchor.** Anchor is a gas-phase refinement with a 2 ps relaxation, not production molecular dynamics. After fixing receptor-preparation defects (chain ends, chain breaks, isolated residues; 1 of 8 receptors ran before, 7 of 8 after), the native pose beat a displaced decoy in 7 of 8 complexes and was labelled "Stable" in 5 of 8. 1CX2 (a large multi-chain structure) exceeded the registered 1,500 s limit and counts as an error; a post-hoc staged run outside the harness finished "Stable" but its wall-clock time is unreliable. Repeated runs still differ in minimised energy by 0.9–25 kcal/mol, caused by CPU floating-point noise in OpenMM's hydrogen placement amplified by an iteration-capped minimisation. Verdicts did not change between repeats, so **only verdicts, not exact energies, should be reported.**

### 3.3 A negative result: the pharmacophore package

A separate pharmacophore package (auto_pharmacophore) builds a pharmacophore model from an empty pocket without a reference ligand. It is not part of MUMO 1.0 and uses its own environment (CDPKit, LGPL-2.1). We tested it on the same 40 held-out complexes used for the Atlas detector, under a frozen protocol (v2.0), including a 40-ligand cross-target screen.

Before this test we found that H-bond features had been labelled with the receptor atom's own role, the opposite of the ligand-side role the model needs. Earlier statements that the matching engine was sound were made with inverted labels. We fixed this on three development targets only (1EVE, 1IEP, 4AWN), and disclosed that state in the protocol.

**Three of four checks failed.** The top pocket was within 4 Å of the ligand in 6 of 40 complexes (0.15; CI 0.07–0.29; floor 0.50; the Atlas detector scored 13 of 40 on the same set). A pocket was returned for 27 of 40 (floor 0.90). The mean AUC of the own ligand among 40 was 0.499 (bootstrap CI 0.498–0.500), no better than ranking by ligand size (0.52 or 0.48). No target's own ligand was matched by its model (0 of 40). The only check passed was a comparison with the protein-centroid baseline, which scored 0. Thirteen complexes ended in a network error (DNS failed mid-run) and counted as failures under the frozen rule; the verdict does not depend on them (6 of 27 on those that ran). We report this as a negative result and do not include the package in MUMO 1.0.

## 4. Discussion

**What MUMO 1.0 can be trusted for.** Retrieval workflows (Scout, Nexus, Compass), sequence search (Helix), structure checks (Atlas Ramachandran and identity), reporting (Quill), property panels (Fate, scope-limited) and request routing were faithful to independent comparators. Pose docking with a stated native ligand worked for 8 of 11 development complexes. Flux and Orbit work but with documented limits (first-step metabolites only; orbital energies on a different scale from DFT).

**What it should not be trusted for.** Blind pocket finding (33%), docking when the ligand must be guessed from a structure with several hetero groups (24 of 30 after a rule that is still list-based), heme-protein redocking, and the exact numbers from Anchor.

**Why report failures this way.** The failures are not incidental. The Pose ligand-choice failure was found only because a fix made after one failure was re-tested on fresh data, and it failed. The pharmacophore package passed none of the pre-registered checks that mattered, after an inversion bug had made earlier internal statements wrong. Pre-registration with fixed floors, errors in denominators and development/held-out separation are what made these findings visible.

**What the intervals say.** Several results rest on small samples. The v1.8 pass sits exactly on its floor, with an interval from 0.63 to 0.90; a true rate near 0.65 would also fit. Docking on 11 complexes has a 43–90% interval.

**Roadmap.** MUMO 1.0 is the set of agents above. Further agents are added one at a time as numbered versions, each with its own frozen protocol and held-out test, and each version's failures are published with it. A mass-spectrum identification workflow (GC-MS and LC-MS/MS, library matching) is in development for a later version; it is not part of this paper. [AUTHORS: the next-version plan may be edited.]

## 5. Limitations

- Integration fidelity, not novelty: MUMO does not improve the wrapped tools, and independent checks that use the same tool and database (for example Helix) show the wrapper is faithful, not that the tool is accurate.
- Tests of the same workflow share one author. Routing labels are one person's judgement on a small set. The LLM intent parser was not tested.
- Docking scoring power and screening power, cross-docking, AlphaFold docking, long solvated MD, binding free energies, orbital surface rendering, comparison with commercial suites and ADMET-AI accuracy on a held-out benchmark were not tested.
- Some held-out labels are keyword-derived and contain ambiguities (disclosed in protocol v1.8).
- Anchor results are gas-phase and not exactly repeatable.
- Fresh-environment re-run of every check from the tagged commits has not yet been done. [TO DO BEFORE SUBMISSION]
- The Ghose and TPSA source papers still need checking before they are cited.

## 6. Conclusions

A chat interface over established tools can be tested workflow by workflow against independent comparators with floors fixed in advance. Doing so found 17 listed defects (one a stale comment), all fixed and regression-tested, and four failed tests that remain open (blind pocket detection, automatic ligand choice and redocking, Anchor repeatability, and Helix paralogue recovery in the default list). MUMO 1.0 is faithful for retrieval, reporting and routing, usable with stated limits for most computation, and not reliable for blind pocket finding, docking without a stated ligand, or exact molecular-dynamics energies. The full record is public so that later versions can be compared against it.

---

## Declarations [TO BE COMPLETED BY THE AUTHORS]

- **Funding:** [TO BE SUPPLIED]
- **Competing interests:** [TO BE SUPPLIED]. MUMO is an education and research project and is not sold.
- **Ethics:** no human participants or animal data were used.
- **Author contributions (CRediT):** [TO BE SUPPLIED]
- **Use of AI assistance:** The validation protocols, check code, runs and this draft were prepared with the assistance of Claude (Anthropic) under the author's direction. The authors are responsible for the content. [Edit to match the target journal's policy.]
- **Data and code availability:** Source code, frozen protocols (`validation/PROTOCOL.md`, tags `validation-protocol-v0.1` to `v2.0`), manifests, checks and run evidence (`validation/runs/`) are in [REPOSITORY/URL TO BE CONFIRMED, with a release tag and DOI]. External data and tools: AutoDock Vina 1.2.5, xTB 6.7.1pre, QM9, BLAST+ 2.17.0 with Swiss-Prot (UniProt download of 2026-10-30), OpenMM, PLIP 3.0, RCSB PDB, ChEMBL, Open Targets, STRING, UniProt, PubChem; hashes are in the manifests and run records.

## References

[TO BE COMPLETED. Cite the original papers and versions for: AutoDock Vina; Meeko; RDKit; ProLIF; PLIP; OpenMM; OpenFF/Amber force fields; GFN2-xTB; ADMET-AI and TDC; Chemprop; BLAST+; Swiss-Prot/UniProt; STRING; ChEMBL; Open Targets; AlphaFold; wwPDB validation and MolProbity/Top8000; QM9; the Ghose filter and TPSA definitions (check source papers first); RCSB PDB; CDPKit (for the pharmacophore negative result). Add pre-registration and software-validation literature the authors wish to cite. No citations have been inserted automatically so that none is invented.]

## Figures

- **Figure 1.** Held-out proportions against the pre-registered floor (`manuscript/figures/fig1_heldout_vs_floors.png`).
- **Figure 2.** Defects found by validation, before and after each fix, on the items where they were found (`manuscript/figures/fig2_defects_before_after.png`).
