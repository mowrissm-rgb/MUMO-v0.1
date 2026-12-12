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

A computational drug-discovery campaign is a chain of decisions, but it is carried out as a chain of
unrelated interfaces. Choosing a target means reading evidence in one web service; finding molecules
that already bind it means querying a second; obtaining a structure means a third, and preparing that
structure means a desktop program with its own conventions about hydrogens, waters and charges; docking
means a command-line binary and a hand-written configuration file; reading the contacts means a plugin
or a script; predicting absorption and toxicity means another web server; and the write-up is assembled
by hand at the end. Figure 1A shows the route.

The cost is not only time. Every handover is a file conversion, and every conversion is a chance to lose
or corrupt something quietly - a protonation state, a chain, a stereocentre. Worse, the steps do not
agree on what the objects are. A "target" is a disease-association score in one service, a target
identifier in a second, a sequence accession in a third and a numbered chain of a crystal structure in a
fourth, and it is the user who must carry the identity across every boundary, correctly, by hand. At the
end there is usually no single record of what was actually run: which structure, which protonation,
which search box, which version of which program. A colleague cannot check the work, and six months
later neither can its author.

Several lines of work have attacked parts of this. **Integrated web servers** automate one stage
thoroughly and well: CB-Dock2, for instance, combines cavity detection, docking and homology-based
pose templates behind a single upload form, and reports serving over two hundred submissions a day [1].
**All-in-one screening platforms** gather many engines under one roof - DockM8 exposes five docking
engines, seventeen pose-selection methods, seventeen scoring functions and five consensus methods
through a graphical interface and a Python API, and reports the useful negative result that no single
strategy wins everywhere [2]. **Model-serving platforms** publish machine-learning predictors as
maintained services, with the architecture itself as the contribution: NERDD runs its predictors as
containerised microservices behind a REST API [3]. Most recently, **agent systems built on large
language models** plan and execute chemistry: ChemCrow couples a language model to eighteen
expert-designed tools and was judged against an unaided model by human experts [4]; Coscientist
composes modules that exchange messages to plan and run experiments [5]; GPCRAgent applies a
multi-agent design to GPCR discovery and carries one disease case from target selection through to an
organoid experiment [6]; ChatDRex places a drug-repurposing workflow behind a chat interface and
measures both its tool use and its hallucination rate [7]; and ChatInvent describes, candidly, how a
single-agent prototype inside a pharmaceutical company had to be rebuilt as an extensible multi-agent
architecture [8]. A recent review surveys the move toward closed-loop agentic systems in discovery [9].

Two gaps remain. The first is **coverage with a single entry point**: the integrated servers and
screening platforms are excellent at one stage but still leave the user to carry identity and files
between stages, while the agent systems that do span stages are built mostly over cheminformatics
toolboxes and rarely include the structural work - fetching and validating a structure, placing a search
box, docking, profiling contacts, refining a pose - that a discovery project actually turns on. The
second gap is **evidence**: platform papers are generally validated, if at all, on a benchmark chosen
after the system was built, and almost never under a protocol fixed in advance, with pass criteria set
before the run and failures published alongside successes. For a platform whose users are, by design,
not specialists in any single one of its stages, that second gap matters most: such a user cannot tell
a good docking result from a bad one, and so is entitled to know which parts of the system have been
tested, how, and where they failed.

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

The second entry path starts from a molecule and no target at all. We pasted the SMILES string of
**paracetamol (acetaminophen)**, `CC(=O)Nc1ccc(O)cc1`, and ran Fate, Flux and Orbit
(`manuscript/case_study/run_case_study_2.py`; evidence in `case_study_2.json`). Paracetamol was chosen
deliberately: its human metabolism is textbook knowledge, so the prediction can be marked against a
known answer instead of merely admired. The whole example took **4.5 seconds**.

**Resolution.** MUMO accepted the string, canonicalised it and returned the formula C8H9NO2. It did
**not** return a name: the reverse lookup from structure to common name came back empty, so the molecule
was handled correctly throughout but never called "paracetamol" in the conversation. A minor gap, and a
real one for a platform that claims to speak plainly to non-specialists.

**Fate** (0.3 s) returned: MW 151.2, LogP 1.35, HBD 2, HBA 2, TPSA 49.3 A^2, one rotatable bond, one
aromatic ring, Fsp3 0.12, QED 0.595, synthetic accessibility 1.41 of 10, no PAINS alerts and one Brenk
alert; predicted high gastrointestinal absorption and likely blood-brain-barrier permeation; Lipinski,
Veber and Egan passed, **Ghose failed**, lead-like yes; verdict "Drug-like (passes Ro5)". The Ghose
failure is worth a sentence to the reader rather than a silent cross: Ghose requires a molecular weight
of at least 160, and paracetamol weighs 151. The filter is reporting that the molecule is *small*, not
that it is bad - the sort of distinction a non-specialist cannot be expected to make unaided, and which
the panel should say out loud.

**The ADMET-AI predictions were unavailable** in this environment: the `admet_ai` package is not
installed in the checkout used for the example, and the machine-learning endpoints returned nothing.
What matters is how that was reported. The result carried a verification block with status
**`unavailable`**, method "ADMET-AI pretrained ML models", and applicability "not established for this
molecule". It did not fall back to a heuristic and present the answer as if the model had run. A
platform that mixes rule-based and learned predictions has to distinguish them under failure, and here
it did.

**Flux** (0.1 s) generated **80 metabolites** over two generations and ranked them, using a SMARTS rule
set adapted from SyGMa [10]. Of the nine first-generation routes, the two ranked highest were
**O-glucuronidation** (score 0.40) and **sulfation** (0.30) - which are, in that order, the two
dominant clearance routes for paracetamol in humans. **Amide hydrolysis** to acetic acid and
4-aminophenol was also found, correctly, as a minor route. Across all 40 reported metabolites the
distribution was 11 phase I and 29 phase II, led by glucuronidation (15) and sulfation (10).

Two things are wrong with that output, and both belong in the paper.

First, **the route that matters most is missing.** Paracetamol's toxicology is dominated by
CYP2E1-mediated oxidation to NAPQI (N-acetyl-p-benzoquinone imine), the reactive quinone imine
responsible for hepatotoxicity in overdose. It is the single most clinically important fact about this
molecule's metabolism, and it does not appear anywhere in the 80 predictions. The rule set performs
aromatic hydroxylation, not the two-electron oxidation of a para-aminophenol to a quinone imine, so no
rule can generate it. A user who asked Flux what the body does to paracetamol would be told about
clearance and not about the hazard.

Second, **one predicted structure is chemically malformed.** The amide-hydrolysis product is emitted as
`[NH]c1ccc(O)cc1` - formula C6H6NO, carrying one unpaired electron - rather than 4-aminophenol,
`Nc1ccc(O)cc1` (C6H7NO). The hydrolysis rule leaves the nitrogen with one hydrogen instead of two,
producing an aminyl radical where it should produce a primary amine. The route is right; the structure
written for it is not.

**Orbit was skipped**, not failed: GFN2-xTB is installed in an isolated environment and was not present
on the machine used for this example, so the frontier-orbital step was recorded as skipped with that
reason. [AUTHORS: either run Orbit on the deployment where xTB is installed and add HOMO, LUMO and the
gap here, or leave the step out of this example and say why.]

Taken together, the two worked examples make the same point from opposite directions. The platform
carries a request end to end, reports its own uncertainty, and writes down what it did - and the parts
that are wrong are visible in the record precisely because the record exists.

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

The nine entries below were read or retrieved through PubMed/PubMed Central during preparation of this
draft, and their DOIs were taken from the record, not from memory. They are numbered as cited in the
Introduction.

1. Liu Y, et al. CB-Dock2: improved protein-ligand blind docking by integrating cavity detection,
   docking and homologous template fitting. *Nucleic Acids Research*. 2022. doi:10.1093/nar/gkac394
   (PMC9252749)
2. Lacour A, et al. DockM8: an all-in-one open-source platform for consensus virtual screening.
   *Journal of Cheminformatics*. 2026. doi:10.1186/s13321-026-01287-2
3. Hirte S, et al. NERDD: a microservices platform for serving molecular prediction models.
   *Journal of Cheminformatics*. 2026. doi:10.1186/s13321-026-01312-4
4. Bran AM, et al. Augmenting large language models with chemistry tools. *Nature Machine
   Intelligence*. 2024. doi:10.1038/s42256-024-00832-8
5. Boiko DA, et al. Autonomous chemical research with large language models. *Nature*. 2023.
   (PMC10733136)
6. Xiao Y, et al. GPCRAgent: a multi-agent platform for GPCR-targeted drug discovery. *Journal of
   Advanced Research*. 2026. doi:10.1016/j.jare.2026.11.006
7. Suewer F, et al. ChatDRex: a conversational multi-agent platform for drug repurposing.
   *JMIR AI*. 2026. doi:10.2196/93862 (PMC13730514)
8. He J, et al. ChatInvent: from a single-agent prototype to a multi-agent architecture for drug
   design. *Drug Discovery Today*. 2026. doi:10.1016/j.drudis.2026.104605
9. Chhetri G. Closed-loop agentic artificial intelligence in drug discovery. *RSC Medicinal
   Chemistry*. 2026. doi:10.1039/d6md00319b
10. Ridder L, Wagener M. SyGMa: combining expert knowledge and empirical scoring in the prediction of
   metabolites. *ChemMedChem*. 2008;3(5):821-832. (Cited as the source of Flux's rule set by the
   software itself; [AUTHORS: verify the DOI against the publisher record.])

[AUTHORS - TOOL AND DATABASE CITATIONS STILL TO ADD. These are deliberately left blank rather than
filled from memory, because a wrong volume or year in a reference list is the kind of error a reviewer
notices first. Each needs its canonical paper: AutoDock Vina 1.2 (Eberhardt et al., J Chem Inf Model
2021), Meeko, ProLIF, OpenMM, OpenFF, GFN2-xTB (Bannwarth et al.), RDKit, ADMET-AI / Therapeutics Data
Commons / Chemprop, BLAST+, Open Targets Platform, ChEMBL, STRING, UniProt, AlphaFold DB, RCSB PDB,
MolProbity / Top8000, Streamlit. Please verify each against the publisher record before submission -
the titles above have been checked, these have not.]

## What this draft still needs

1. **Two defects found by worked example 2, to be recorded as protocol items, not quietly patched:**
   Flux's rule set cannot generate NAPQI from paracetamol (no quinone-imine oxidation rule), and its
   amide-hydrolysis rule emits an aminyl radical instead of a primary amine. The second is a
   straightforward fix; both need a frozen test before and after.
2. **The comparison paragraph in the Discussion**, setting MUMO against references [1]-[8] point by
   point: what each does better, and what MUMO adds.
3. **Tool and database citations** (see the note in the References section). The nine papers cited in
   the Introduction are verified; the tool references are not yet written and must not be filled from
   memory.
4. **Author list, affiliations, corresponding author, funding, licence and the repository URL.**
5. **One canonical service URL.** Three front ends are live - `mumo-landing.vercel.app`,
   `mumo-landing-nine.vercel.app` and the Streamlit app at `mowriss-mumo.hf.space`, which currently
   redirects to the first of these. The paper must name one, and `LANDING_URL` in `src/mumo_chat.py`
   should agree with it.
6. **Figure resolution.** The screenshots in `figures/screens/` are JPEGs at browser-pane size, good
   enough to read and to lay out, below what most journals require (commonly 300 dpi PNG or TIFF).
   They should be recaptured at publication resolution once the figure selection is final.
7. **Protocol v1.9**, the pocket-selection re-test. Three independent observations now point at the
   same weakness - the selenomethionine grid centre (section 4.1), the Roc-domain structure chosen
   for a kinase-domain ligand (4.1), and a sub-nanomolar inhibitor scoring at -4.2 kcal/mol from a
   sequence-annotated box (3.5). A fresh held-out set should include apo structures, cofactor-only
   structures, selenomethionine-phased structures and known-pocket controls.
