# How comparable tool/platform papers are written, and what MUMO 1.0 should copy

Prepared 2026-12-12. Seven published papers were read (full text where open access, abstract and metadata otherwise) through PubMed and PubMed Central. All are "here is our tool" papers, not benchmark papers. Sources are listed at the end with DOIs.

## 1. The two closest siblings

### CB-Dock2 (Nucleic Acids Research, web-server issue, 2022) — full text read
The best template for the **interface and screenshot** part of a tool paper. Its whole structure is:

1. **INTRODUCTION** — why the problem matters; the state of the art named one by one; "CB-Dock is a server developed by our lab"; **evidence of real use** ("over 200 task submissions worldwide per day", plus named papers by other groups that used it); then an explicit numbered list of **why people use it**: (i) quick results, (ii) high accuracy, (iii) easy-to-use web interface, (iv) exploratory capability. Ends with "Herein, we present an updated version...".
2. **OVERVIEW AND NEW FEATURES**
   - *Computational pipeline* — four named steps (data input → data processing → detection and docking → visualisation and analysis) with **Figure 1, the pipeline diagram**.
   - *New feature: template-based docking* — the method, the database behind it, and a **benchmark against named competitors** (Figure 2: success rate of CB-Dock2 vs CB-Dock, FitDock, then vs MTiAutoDock, SwissDock, COACH-D).
   - *New feature: reconfiguration of input and output interfaces* — pure interface description, carried by **Figures 3 and 4, which are annotated screenshots** with panels (A) submission of protein, (B) ligand drawing window, (C) job list and status, (D) interactive result view. The text walks the reader through the panels: "Firstly... Secondly... Thirdly... Fourthly...".
   - *Other optimisation* — a speed fix, with a number (4–5× faster, 50 s for a 2,500-residue protein).
3. **CONCLUSIONS AND FUTURE PERSPECTIVES** — one paragraph of what it now does, then **a frank paragraph of shortcomings** (cannot tell asymmetric unit from biological assembly; does not fix missing residues; no receptor flexibility).
4. **DATA AVAILABILITY** — one line, the URL.

Note what carries the paper: a pipeline figure, two screenshot figures, one benchmark figure, one honest limitations paragraph. The validation is a single figure, not the paper.

### ChatDRex (JMIR AI, 2026, "Platform Development Study") — full text read
The best template for a **conversational multi-agent** platform, which is what MUMO is. Headings in order:

- **Introduction** — Figure 1: *the traditional manual workflow (A) against the platform's workflow (B)*. This is the "advertisement" figure.
- **Methods**: the system; **agent architecture** (Figures 2–4: the multi-agent architecture with **numbered message steps (1)(2)(3)**, the single-agent architecture, one specialist agent's internals); Evaluation; Technologies Used; Ethical Considerations.
- **Results**: Tool validation (**Table 1: every agent and the tools it owns**; Figure 5: per-tool accuracy); hallucination detection (Figure 6); user study; then **"Example Workflow for Huntington Disease" (Figure 7: a condensed real conversation, end to end)** and a second example workflow.
- **Discussion**: Principal Findings → Comparison With Prior Work → Limitations → Future Directions → Conclusions.

The validation sits inside Results as one of several subsections, and two worked examples do the persuading.

## 2. The other five, and what each adds

- **GPCRAgent** (Journal of Advanced Research, 2026) — multi-agent platform for GPCR drug discovery. Adds: benchmark accuracies against general-purpose LLMs (85%, 90%, 83%), then a **disease case study carried all the way through** (idiopathic pulmonary fibrosis → LPAR1 prioritised → ligands → docking → molecular dynamics → an experiment in kidney organoids), then the public URL. The case study is the centrepiece.
- **ChatInvent** (Drug Discovery Today, AstraZeneca, 2026) — the honest-engineering genre: how a proof-of-concept single agent **became** an extensible multi-agent architecture with a GUI, what was learnt, what still hurts. Useful model for MUMO's specialist-split story (three crashes, then the split).
- **DockM8** (Journal of Cheminformatics, 2026) — "all-in-one open-source platform". Adds: capability counting in the abstract (**5 docking engines, 17 pose-selection methods, 17 scoring functions, 5 consensus methods**), GUI *and* Python API, evaluation on three standard datasets, and a required **"Scientific contribution"** paragraph (a Journal of Cheminformatics rule) that states plainly what is new. Also states a negative finding: no strategy wins everywhere.
- **NERDD** (Journal of Cheminformatics, 2026) — microservices platform paper; the architecture and the technology stack *are* the contribution (Kafka, Kubernetes, containers, REST API).
- **ChemCrow** (Nature Machine Intelligence, 2024) — LLM + 18 expert-designed tools; Figure 1 is the task-solving loop (thought → action → action input → observation), Figure 2 the toolset, then a worked example (DEET synthesis), expert human evaluation against plain GPT-4, and a **safety/misuse section**.
- **Coscientist** (Nature, 2023) — modules exchanging messages, with the Planner module highlighted in the architecture figure; six demonstration tasks.

## 3. The recipe these papers share

1. **Title**: `NAME: a <kind of platform> for <what it does>`. Not a question, not a validation claim.
2. **Abstract**: problem → what the tool is → **capabilities counted** → one headline performance number → **the URL**.
3. **Introduction**: why the field needs it → what exists and where each falls short (named) → "Here we present NAME" → a numbered list of its advantages.
4. **Architecture and implementation**: one pipeline/architecture figure with numbered steps; a table of modules and the tools behind them; the technology stack.
5. **The interface**: annotated screenshots, panels (A)–(D), walked through in the text.
6. **Evaluation**: one section, benchmarks against baselines or competitors, standard sets.
7. **Worked examples**: one or two end-to-end case studies with real output. This is what readers remember.
8. **Discussion**: comparison with prior work → **limitations, stated plainly** → future directions.
9. **Availability**: URL, licence, repository, data.

Figure budget in these papers is 4–7: overview, architecture, 1–2 screenshots, 1 benchmark, 1–2 case-study outputs.

## 4. What this means for the MUMO manuscript

The current draft (`MUMO_1.0_draft.md`) is a validation paper: it opens with protocols and floors. Under the pattern above, that is section 6 of 9. The rewrite inverts it:

| Pattern slot | MUMO content | Status |
|---|---|---|
| Title | "MUMO: a chat-first multi-agent platform for drug discovery and development" | to write |
| Abstract with counts and URL | 11 workflows, 10+ external tools and databases, one chat entry point; live at mowriss-mumo.hf.space | to write |
| Introduction + advantages list | fragmented tools; no single conversational entry; the three crashes and the specialist split | to write |
| Fig 1 overview | manual multi-tool workflow (A) vs one MUMO conversation (B) | **to draw** |
| Fig 2 architecture / workflow tree | chat → router → 11 agents → tools, with resilience layer and numbered message steps | **to draw** |
| Table 1 | each workflow, its job, the tool behind it, its inputs and outputs | from README |
| Figs 3–4 interface | annotated screenshots of the live app: chat, target panel, docking result, report | **needs screenshots** |
| Case study 1 | disease → target → ligand → structure → dock → interactions → ADMET → report, one real run | **to run** |
| Case study 2 | a single-entry run (paste a SMILES → Fate + Flux + Orbit), showing every entry point works alone | **to run** |
| Fig 5 example result | a real docking pose with its redock RMSD (6GEO redocked at 0.81 Å is the best recorded) | **to render** |
| Evaluation section | the whole current validation paper, condensed to ~1.5 pages, one summary table, one figure | have it |
| Limitations | the open failures, stated as CB-Dock2 does | have it |
| Availability | repository, licence, protocols and run evidence | have it |

The validation work is not wasted: it becomes the Evaluation section plus a supplementary file, and it is what will make this paper harder to reject than the typical tool paper, most of which report no held-out test at all.

## Sources

Read through PubMed and PubMed Central (attribution per their terms):

- CB-Dock2: Liu et al., Nucleic Acids Research 2022; [10.1093/nar/gkac394](https://doi.org/10.1093/nar/gkac394) (full text, PMC9252749)
- ChatDRex: Süwer et al., JMIR AI 2026; [10.2196/93862](https://doi.org/10.2196/93862) (full text, PMC13730514)
- GPCRAgent: Xiao et al., Journal of Advanced Research 2026; [10.1016/j.jare.2026.11.006](https://doi.org/10.1016/j.jare.2026.11.006)
- ChatInvent: He et al., Drug Discovery Today 2026; [10.1016/j.drudis.2026.104605](https://doi.org/10.1016/j.drudis.2026.104605)
- DockM8: Lacour et al., Journal of Cheminformatics 2026; [10.1186/s13321-026-01287-2](https://doi.org/10.1186/s13321-026-01287-2)
- NERDD: Hirte et al., Journal of Cheminformatics 2026; [10.1186/s13321-026-01312-4](https://doi.org/10.1186/s13321-026-01312-4)
- Closed-loop agentic AI in drug discovery (review, for the introduction): Chhetri, RSC Medicinal Chemistry 2026; [10.1039/d6md00319b](https://doi.org/10.1039/d6md00319b)
- ChemCrow: Bran et al., Nature Machine Intelligence 2024; [10.1038/s42256-024-00832-8](https://doi.org/10.1038/s42256-024-00832-8)
- Coscientist: Boiko et al., Nature 2023 (PMC10733136)
