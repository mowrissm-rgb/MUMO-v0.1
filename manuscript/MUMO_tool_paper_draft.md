# MUMO: a chat-first multi-agent platform that runs a drug-discovery workflow from one conversation

**Authors:** [AUTHOR LIST TO BE SUPPLIED]
**Affiliations:** [TO BE SUPPLIED]
**Corresponding author:** [TO BE SUPPLIED]
**Target journal:** [TO BE DECIDED — written to the shape used by software and web-server papers; see `PATTERN_ANALYSIS.md`]
**Draft:** v2, 2026-12-12. Replaces the validation-first draft (`MUMO_1.0_draft.md`), which becomes the Evaluation section and the supplement.
**Live service:** https://mowriss-mumo.hf.space — **Code:** [REPOSITORY URL TO BE CONFIRMED]

---

## Abstract

Computer-aided drug discovery is carried out in pieces. A target comes from one web service, its ligands from another, a structure from a third, docking from a desktop program, contacts from a plugin, ADMET from a server, and the report is assembled by hand. Each handover costs a file conversion and a chance to make a mistake, and no single record says what was actually run.

We present **MUMO**, a chat-first platform in which **eleven workflows** — target discovery, ligand retrieval, structure preparation and validation, docking, interaction profiling, molecular dynamics, quantum orbital calculations, ADMET, metabolism, protein-interaction networks and reporting — are driven from **one conversation**. A request in plain language is parsed, routed to the workflows it needs, and run in order; the result appears in a panel beside the chat and in a run-evidence file that records every call, tool version and file hash. Each workflow is backed by an established tool (AutoDock Vina, OpenMM, GFN2-xTB, RDKit, ADMET-AI, BLAST+, ProLIF) or a public database (Open Targets, ChEMBL, STRING, UniProt, AlphaFold, RCSB PDB). A registry and resilience layer keeps the chat alive when a heavy native component crashes, which had previously taken the whole service down three times.

Unusually for a platform description, **every workflow was tested against an independent comparator under a protocol written, frozen and version-tagged before the run**, with pass floors fixed in advance and errors counted as failures. These tests found and fixed 17 defects and left four failures open, all reported here: blind pocket detection finds the ligand site in 13 of 40 held-out complexes, automatic ligand choice reaches 24 of 30 after a cofactor rule, gas-phase refinement is not exactly repeatable, and paralogue recovery misses its floor in the default hit list.

MUMO is free for education and research at https://mowriss-mumo.hf.space.

**Keywords:** drug discovery platform; multi-agent system; conversational interface; molecular docking; ADMET; software validation

---

## 1. Introduction

[INTRO PARAGRAPH 1 — the fragmentation problem. Each step of a computational campaign lives in its own interface, with its own file format and its own notion of what a "target" is. Figure 1A.]

[INTRO PARAGRAPH 2 — what exists now, named and credited: integrated web servers that automate one stage well (for example blind docking servers that combine cavity detection with docking); all-in-one screening platforms that expose many docking engines and scoring functions through a graphical interface; model-serving platforms that publish machine-learning predictors as web services; and, most recently, agent systems built on large language models that orchestrate chemistry tools, plan syntheses or propose repurposing candidates. Cite CB-Dock2, DockM8, NERDD, ChemCrow, Coscientist, ChatDRex, GPCRAgent, ChatInvent — full details in `PATTERN_ANALYSIS.md`.]

[INTRO PARAGRAPH 3 — the gap MUMO fills: those systems are either one stage made excellent, or an agent layer over a chemistry toolbox without the structural stages; few give a non-programmer a single conversational entry point that runs target discovery, structure work, docking, simulation, properties and reporting, and fewer still publish a pre-registered test of each stage.]

**Here we present MUMO.** Its design rests on four decisions:

1. **One entry point, many entry paths.** A user may start from a disease, a target, a ligand, a pasted SMILES string, an uploaded structure or a spreadsheet. Every workflow also works alone.
2. **Real tools, not reimplementations.** Each workflow wraps an established program or database, so results are comparable with what a specialist would obtain, and every version is recorded.
3. **The chat must survive its own heavy components.** Docking, molecular dynamics and quantum chemistry are native code that can crash the process. MUMO isolates them behind a registry and a resilience layer.
4. **The platform is tested, and the tests are published.** Each workflow has a frozen protocol, a floor fixed before the run, and saved evidence, including for the tests it failed.

## 2. MUMO: overview and architecture

### 2.1 From one request to one answer

Figure 1 contrasts the usual route with MUMO. Figure 2 shows the architecture. A request passes through five stages:

1. **Front door.** The chat parses intent and fills the slots a workflow needs (a disease, a gene, a ligand, a structure), asking the user only for what is missing.
2. **Request router.** `dispatch.py` maps the request to one or more workflows, in the order the user asked for them, and recognises requests that are out of scope rather than guessing.
3. **Workflows.** Eleven agents (Table 1), each owning one job and one set of tools.
4. **Tools and databases.** The external programs and services behind the agents.
5. **Result panel and run evidence.** Structures, poses and tables appear beside the chat; a JSON record and an optional `.docx`/PDF report capture what was run.

### 2.2 The eleven workflows

**Table 1. The workflows, what each does, and what stands behind it.**

| Workflow | What the user asks for | Backed by | Typical input → output |
|---|---|---|---|
| **Compass** | targets for a disease | Open Targets | disease name → ranked targets with association scores |
| **Scout** | known ligands for a target | ChEMBL | gene or target name → potent measured binders with SMILES and pChEMBL |
| **Nexus** | the network around a protein | STRING | protein → interaction partners, enrichment |
| **Helix** | sequence relatives | BLAST+ 2.17.0, Swiss-Prot | sequence or accession → ranked homologues, optional species filter |
| **Atlas** | a structure, prepared and checked | UniProt, RCSB PDB, AlphaFold, Top8000/MolProbity | gene → accession, structure, Ramachandran validation, candidate site |
| **Pose** | docking and contacts | AutoDock Vina 1.2.5, Meeko, ProLIF | receptor + ligand → poses, scores, residue contacts |
| **Anchor** | does the pose hold | OpenMM, OpenFF | complex → gas-phase refinement, stability verdict |
| **Orbit** | electronic properties | GFN2-xTB | molecule → HOMO, LUMO, gap |
| **Fate** | is it drug-like, is it safe | ADMET-AI (TDC/Chemprop), RDKit | SMILES → property panel, rule filters, ADMET predictions |
| **Flux** | what the body does to it | SMARTS transformation rules | SMILES → predicted metabolites and routes |
| **Quill** | write it up | python-docx, Playwright, matplotlib | any run → `.docx`/PDF report and run-evidence JSON |

### 2.3 Keeping the chat alive

MUMO was taken down three times by the same failure: one heavy native component segmentation-faulted and the container died, taking the chat with it. The fix was a **specialist split**: workflows are declared in a registry, and calls pass through a resilience layer with a circuit breaker, so a workflow that dies is reported as failed while the conversation continues. The registry, client and referral behaviour were tested against a dead address and a deliberately broken server (section 5). **In the present release every specialist runs in-process**: the HTTP client and one deployed specialist service exist but the chat does not call them, and the README states this. [AUTHORS: keep this sentence. It is the honest version, and the earlier README claim was corrected on 2026-11-08.]

### 2.4 What MUMO records

Every run writes an evidence file: the request, the workflows chosen, each external call, the version of every tool, the hash of every file and the result. Quill turns the same record into a report. This is what makes a MUMO result checkable by someone who was not there, and it is also what made the validation in section 5 possible.

### 2.5 Implementation

Python; Streamlit front end; Supabase for optional sign-in and cross-device history; Docker image deployed on Hugging Face Spaces. Heavy stacks (OpenMM, GFN2-xTB) live in isolated environments so their dependencies cannot break the chat. [AUTHORS: add versions, container size and anything else you want on record.]

## 3. The web interface

MUMO is used through a browser; nothing is installed. This section walks through what a visitor sees,
in the order they meet it. Every panel reproduced here is a capture of the running public service,
unretouched.

### 3.1 The front door

**Figure 3** shows the landing page (`figures/screens/app_landing_hero.jpg`). It states what the
platform does in one line - from a disease to a docked molecule - and names the engines behind it
rather than hiding them: AutoDock Vina 1.2, ADMET-AI predictions, free and open. Panel B of the same
figure (`app_landing_pipeline.jpg`) is the five-stage pipeline of section 2.1 as the service presents
it to users: **Describe > Resolve > Dock > Analyse > Explain & export**.

### 3.2 The chat

**Figure 4A** (`app_chat_entry.jpg`) shows the entry screen. There is one prompt - *What would you like
to investigate?* - one message box, and three shortcut buttons for the workflows users reach for most
(Docking setup, Fate ADME, Orbit HOMO/LUMO). A left sidebar keeps previous sessions, so a conversation
can be returned to. There are no forms, no required fields and no order the user must follow: the
request is a sentence.

### 3.3 Watching a run

Docking takes minutes, and MUMO says so while it works. **Figure 4B** (`app_run_progress.jpg`) is the
progress panel during a live run: which ligand is being docked and how far through the list it is
(*Docking MLi-2 (1/1)*), a pocket check reporting how many receptor atoms fall inside the search box
(532 here), elapsed time, and a statement that the worker runs independently of the browser tab, so a
closed laptop does not lose the run.

### 3.4 Reading a result

**Figure 4C** (`app_dock_results.jpg`) is the result panel for that run. MUMO reports the best Vina
affinity, an estimated Ki, ligand efficiency, a Vinardo rescore and whether the two scoring functions
agree, pose consistency across replicas, interaction and hydrogen-bond counts, and - set apart from the
numbers - its own **confidence** and **reliability** verdicts. Below the table a method line records the
settings used: exhaustiveness 16, three replicas, and how the search box was placed. Beside it sit the
exports: run evidence as JSON, the results as CSV, the docked complex, ligand and receptor as
PDB/SDF/MOL2 for PyMOL, Maestro or Discovery Studio, and a full .docx report.

**Figure 5** is the pose. Panel A (`app_pose_3d_site.jpg`) is the interactive 3D viewer zoomed to the
binding site, with the docked ligand in sticks and each detected contact drawn as a dashed connector to
its labelled residue; panel B (`app_interactions_2d.jpg`) is the matching 2D interaction map, with the
ligand's structure and a coloured circle for each contacting residue. Both views are generated from one
analysis, so the residues and counts in the diagram, the viewer and the results table cannot disagree -
a failure mode common enough in docking write-ups to be worth designing out.

### 3.5 What the interface refuses to do

The run reproduced in Figures 4 and 5 is instructive, and it is the real output, not a chosen one. Asked
to *find a target for Parkinson disease and dock the strongest known ligand against it*, MUMO resolved
the target to LRRK2, chose the potent LRRK2 inhibitor **MLi-2**, placed its search box on the
UniProt-annotated active site (53 residues), and docked three replicas at exhaustiveness 16. The result:
best affinity **-4.202 kcal/mol**, estimated Ki **831.60 uM**, ligand efficiency 0.15, Vinardo rescore
-2.997 kcal/mol with both functions agreeing, **2 of 6 poses** consistent, and one contact - a hydrogen
bond to GLN2127(A).

MLi-2 is a sub-nanomolar LRRK2 inhibitor. A docking score of -4.2 kcal/mol and a predicted Ki in the
hundreds of micromolar is not a description of that molecule's real affinity; it is what default blind
docking returns when the box is placed from a sequence annotation rather than a known pocket. What
matters for a platform aimed at non-specialists is what MUMO then displayed: confidence **"Lower"**,
reliability **"Low"**, and the replicate spread (-2.382 +/- 1.417 kcal/mol) printed beside the best
score. It did not announce a hit. The interface is built so that a weak, inconsistent result looks weak
and inconsistent to a reader who does not know how to interrogate a docking score - which is the
audience most likely to be misled by one.

## 4. Worked examples

### 4.1 From a disease to a docked pose

One request, carried from a disease name to a docked pose and a property panel, through the same
functions the chat calls (`manuscript/case_study/run_case_study.py`; evidence in `case_study_1.json`).
The whole chain took **86 seconds**. Nothing below is selected or retouched.

- **Compass** resolved *Parkinson disease* to MONDO_0005180 and returned ten evidence-ranked targets
  (6.4 s). The five strongest were **LRRK2** (0.879), ATP13A2 (0.871), SNCA (0.871), PRKN (0.852) and
  PINK1 (0.851). MUMO carried the top target forward.
- **Scout** resolved LRRK2 to CHEMBL1075104 and returned its ten most potent measured binders at
  pChEMBL ≥ 6.0 (18.3 s). The strongest, **CHEMBL3969077**, has a reported Ki of 0.06 nM
  (pChEMBL 10.22).
- **Atlas** mapped LRRK2 to UniProt **Q5S007** and retrieved an experimental structure linked to that
  accession, **PDB 2ZEJ chain A** (3.6 s), recording the download URL and the file's SHA-256. It kept
  the one annotated protein chain (151 residues, 1,203 atoms) and dropped chain B, which contains no
  amino-acid residues.
- **Pose** prepared the receptor with Meeko, protonated the ligand at pH 7.4 and docked it in three
  replicas (56.7 s). Best affinity **−4.66 kcal/mol**, replicate mean −4.648 with a standard deviation
  of 0.005 (so the number is reproducible), Vinardo rescoring −3.32, the two scoring functions in
  agreement. MUMO's own pose check reported **"Scattered poses"** (consistency 0.33 over six poses).
- **Fate** returned the panel for the same molecule (0.3 s): MW 328.4, LogP 3.89, TPSA 82.3 Å²,
  QED 0.598, synthetic accessibility 2.76, no PAINS or Brenk alerts, Lipinski, Veber, Ghose and Egan
  all passed, predicted high gastrointestinal absorption and unlikely blood–brain-barrier permeation,
  verdict "Drug-like (passes Ro5)".

**Two things went wrong, and both are worth more to the reader than a clean run.**

First, **the structure is the wrong domain for this ligand.** 2ZEJ is the Roc GTPase domain of LRRK2
("Structure of the Roc domain from the Parkinson's disease-associated leucine-rich repeat kinase 2
reveals a dimeric GTPase"), while the ChEMBL binders of LRRK2 are kinase-domain inhibitors. Atlas
retrieved a structure that is correctly linked to the right protein, and is the wrong part of it. The
user must name the structure, or check the domain, whenever the target is a multi-domain protein.

Second, **the docking box was centred on a selenomethionine residue.** The grid source MUMO recorded is
`co-crystal ligand 'MSE' (8 atoms)`. Chain A of 2ZEJ contains only selenomethionine (a modified amino
acid used for crystallographic phasing), GDP and a magnesium ion. MUMO's ligand rule correctly rejected
GDP as a cofactor, then took the largest remaining hetero group — a selenomethionine residue, which is
part of the protein chain, not a ligand. Modified residues are absent from MUMO's exclusion list. The
held-out tests of that rule (section 5) could not see this: every complex in those sets was chosen to
contain a drug-like ligand of 15 to 45 heavy atoms, which always outweighs an 8-atom residue. The
defect appears only on structures with no drug-like ligand, which is exactly the blind case.

The consequences are visible in the result and were reported by MUMO itself: a weak best score
(−4.66 kcal/mol) and a "Scattered poses" verdict. The platform did not claim a binder. **This defect
is recorded, not yet fixed:** excluding modified residues changes the ligand rule, and the protocol
followed here requires any change made after seeing a result to be re-tested on a fresh set under a
new protocol version. [AUTHORS: that re-test is planned as protocol v1.9, with a held-out set that
deliberately includes apo and cofactor-only structures.]

### 4.2 A single molecule, pasted

A second example starting from a SMILES string alone, with no target: Fate returns the property panel and rule filters, Flux predicts the first-step metabolites and draws the routes, Orbit returns the frontier orbital energies. This shows that each entry point stands alone. [TO RUN AND FILL IN.]

## 5. Evaluation

The platform was tested workflow by workflow against independent comparators. Protocols were written, committed and git-tagged (`validation-protocol-v0.1` … `v2.0`) **before** the run they govern; each pass criterion is a floor fixed in advance; errors count as failures; nothing was dropped or replaced; any change made after seeing a result was re-tested on a fresh set chosen by a fixed rule and seed. All protocols, checks, manifests and run records are in the repository.

**Table 2. Evaluation summary.** [Condensed from `MUMO_1.0_draft.md` Table 2 — keep the same rows, which are already written and checked against the saved runs.]

Results in brief:

- **Faithful retrieval and reporting.** Report fields reproduced the run-evidence record 1,179 of 1,179; ligand lists, interaction networks, target evidence and BLAST hit lists matched independent queries; Ramachandran classes agreed with wwPDB validation reports for all 8,838 residues tested, with 99.69% of angles within 0.2°.
- **Docking.** Native redocking placed 8 of 11 complexes under 2 Å (73%, 95% CI 43–90%).
- **Interactions.** On 30 held-out complexes, hydrogen-bond recall was 0.65 with MUMO's hydrogen-orientation fix against 0.53 without it (gain +0.06 to +0.17, bootstrap 95%).
- **Properties and metabolism.** The RDKit panel matched PubChem; metabolite recall against curated human metabolism was 0.41 with ranking AUC 0.815 (CI 0.777–0.852).
- **Routing.** 48 of 48 request cases, 0 of 25 false triggers, 12 of 12 out-of-scope cases.

**The four open failures are stated here and not buried.** Blind pocket detection finds the ligand site within 4 Å in **13 of 40** held-out complexes (33%, CI 20–48%; floor 50%), clearly better than the protein centroid (2 of 40) but not good enough to trust alone. Automatic ligand choice, after the cofactor rule, is right in **24 of 30** fresh complexes — exactly at the 80% floor, with an interval of 0.63–0.90 — and the earlier version failed outright (9 of 20, with redocking at 1 of 20). Anchor's repeat runs differ by 0.9–25 kcal/mol, so verdicts may be reported but exact energies may not. Helix recovers paralogues in only 6 of 9 proteins in the default 25-hit list (floor 8); a species filter fixes this but is not yet wired to the chat.

Validation also found 17 defects that are now fixed and regression-tested, including a filter that counted the wrong atoms, an encoding failure that broke every orbital calculation on Windows, and a ligand-exclusion mismatch that made docking silently skip a receptor. Figure 6 and Figure 7 summarise the held-out results against their floors and the defects before and after each fix.

A separate pharmacophore package was tested under the same regime and **failed** (top pocket within 4 Å for 6 of 40; own-ligand AUC 0.499). It is not part of this release and is reported as a negative result in the supplement.

## 6. Discussion

**Comparison with prior work.** [TO WRITE: against blind-docking servers (one stage, done very well), all-in-one screening platforms (deep but specialist-facing), model-serving platforms (infrastructure), and LLM agent systems (orchestration over mostly cheminformatics tools). MUMO's distinguishing claims: eleven stages including structure, docking, MD and QM behind one conversation; a resilience design born from real outages; and a published pre-registered test of each stage, which the comparators largely do not report.]

**Limitations.** MUMO wraps tools; it does not improve them, and a faithful wrapper of an inaccurate method is still inaccurate. Blind pocket finding, docking without a stated ligand, heme-protein redocking and exact refinement energies should not be relied on. ADMET-AI's own accuracy was not tested. The remote-specialist path is not wired to the chat. The intent parser was not tested, and routing labels are one person's judgement on a small set. Validation was performed by the authors, on one machine, and a fresh-environment re-run is still outstanding.

**Future directions.** Further workflows are added one at a time as numbered versions, each with its own frozen protocol and held-out test, and each version's failures published with it. A mass-spectrum identification workflow (GC-MS and LC-MS/MS library matching) is in preparation for the next release.

## 7. Availability

Free for education and research at **https://mowriss-mumo.hf.space**. Source code, protocols, checks and run evidence: [REPOSITORY URL AND RELEASE TAG]. Licence: [TO CONFIRM]. MUMO is not a commercial product and is not for clinical use.

## Declarations

[Funding, competing interests, CRediT contributions, AI-assistance statement and data availability — carry over from `MUMO_1.0_draft.md`.]

## References

[TO COMPLETE. Tools: AutoDock Vina, Meeko, RDKit, ProLIF, PLIP, OpenMM, OpenFF, GFN2-xTB, ADMET-AI/TDC, Chemprop, BLAST+, python-docx. Databases: Open Targets, ChEMBL, STRING, UniProt, AlphaFold, RCSB PDB, Swiss-Prot, wwPDB/MolProbity, QM9, PubChem. Comparable platforms: CB-Dock2, DockM8, NERDD, ChemCrow, Coscientist, ChatDRex, GPCRAgent, ChatInvent — DOIs in `PATTERN_ANALYSIS.md`. No citation has been inserted automatically, so that none is invented.]

---

## What this draft still needs

1. **Screenshots (Figures 3 and 4).** Not captured. The Browser pane in this environment cannot render, and Playwright's browser is not installed. Either the authors supply screenshots of the live service, or the Playwright Chromium bundle (~130 MB, from Microsoft's Playwright CDN) is installed so they can be captured reproducibly at a fixed window size.
2. **Case-study numbers** (section 4.1) and the second example (4.2).
3. **Figure 5**, the docked pose image.
4. **Introduction prose** and the comparison paragraph in the Discussion.
5. **References.**
