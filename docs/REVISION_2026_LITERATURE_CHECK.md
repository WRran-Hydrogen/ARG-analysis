# Literature check, December 2026: has any of this been published already?

Run against the three supplementary analyses of `REVISION_2026_SUPPLEMENTARY_ANALYSES.md`, and against
the main claim of the paper. The question asked was the blunt one — is our result already somebody
else's result.

**Short answer: no, and the closest literature makes the giant-virus section more interesting rather
than less.** But there is an active 2024–2026 controversy that our paper walks straight into, and the
framing should be chosen deliberately rather than by accident.

How to read the confidence marks: *read* means the full text or the verbatim article body was read;
*abstract* means title, abstract and search-engine summary only; *secondary* means it is known here
only through another paper's description of it. Nothing below was taken from memory without a check.

---

## 1. The one that matters most: giant-virus β-lactamases are a different superfamily

Every published report of a "β-lactamase" in a giant virus that this check found concerns the
**metallo**-β-lactamase (MBL) fold. Ours is the **serine** β-lactamase / transpeptidase fold
(PF00144, PF13354, PF00905). These are two unrelated superfamilies with different catalytic
chemistry — a zinc centre against a serine nucleophile — that share a name and nothing else.

- Rodrigues et al. 2020, *Sci Rep* 10:21075, "A protein of the metallo-hydrolase/oxidoreductase
  superfamily with both beta-lactamase and ribonuclease activity is linked with translation in giant
  viruses" (*abstract*). A Tupanvirus deep-ocean gene whose product has an MBL fold with RNase and
  promiscuous β-lactamase activity, inhibited by sulbactam. MBL fold, not ours.
- A β-lactamase gene reported in 21 NCLDV genomes (*secondary*, via Yi et al. 2024's background).
  **Resolved on a second pass: these 21 are the same work.** They are the phylogenetic cluster of
  the Tupanvirus MBL-fold gene, not an independent finding, and one of those clusters sits close to
  two genes of *Acanthamoeba castellanii*, the amoebal host — which the authors read as transfer
  between giant virus and host. Metallo fold throughout. Not prior art for us.
- Dihydrofolate reductase or β-lactamase genes in eight permafrost NCLDV genomes (*secondary*, via
  Yi et al. 2024, which cites a separate study this check could not identify). An annotation-level
  observation with no family assignment and no fold evidence — exactly the category Barth's critique
  is about. It cannot be ruled out as serine-fold, but nothing supports it either, and it is not a
  characterised finding to be scooped by.

**No search in this check returned a report of a serine β-lactamase, penicillin-binding protein or
DD-transpeptidase homologue in Nucleocytoviricota.** A targeted search for exactly that came back
empty, and the two reports that looked as though they might be exceptions both resolve to the
metallo fold or to a bare annotation. Our 94 PF00144 giant-virus lineages appear to be unreported.

This is the sentence the giant-virus section should open with, because a reader who knows the
Tupanvirus work will otherwise assume we are repeating it.

---

## 2. The controversy our paper lands in

There is a live dispute about whether giant viruses carry antibiotic resistance genes at all.

- Yi et al. 2024, *Nat Commun* 15:7536, "Giant viruses as reservoirs of antibiotic resistance genes"
  (*abstract*). 1,416 NCLDV genomes; reports that 39.5% encode ARGs, associated with mobile elements
  and putative virulence factors; functional tests on trimethoprim resistance in *E. coli*.
  **Its own search found no β-lactamase genes** in giant viruses — it found streptogramin *vat*
  acetyltransferases instead.
- Barth 2025, *Nat Commun* 16:8539, Matters Arising, "Giant virus genomes are unlikely to be
  reservoirs of antibiotic resistance genes" (*abstract*). Argues the 39.5% comes from
  overclassifying gene groups — *dfr*, *rif*, *ileS*, ABC-F proteins — as ARGs, and concludes there
  is no evidence that nucleocytoviruses act as resistance reservoirs in nature.
- Yi, Liang and Li 2025, *Nat Commun* 16:8540, the reply (*abstract*). Defends parts of the
  classification; concedes the putative determinants are not in themselves indicative of clinical
  risk.
- Vasquez et al. 2026, *Nat Microbiol* 11(9):2634–2646, "Genomic catalogue of giant viruses reveals
  expanded diversity and functional potential" (*read*, article body verbatim; Methods and Discussion
  via summary only). 8,508 species-level representatives from 18,727 GVMAGs. Reports ARG-*like*
  homologues — dfr/dfrA-like n = 1,604, van-like n = 140, mupirocin-associated n = 114, five
  msbA-like — with heavily hedged wording: no evidence they confer resistance in bacteria, and they
  should be read as viral homologues of drug-targeted enzymes rather than confirmed resistance
  determinants.

The dispute is stuck where homology-based arguments always get stuck: one side says a homologue is a
resistance gene, the other says homology is not function, and neither side has evidence that
discriminates. Claverie's quoted position — homologous genes in giant viruses do not necessarily
perform the same function as in bacteria — is the whole argument in one sentence, and it is an
assertion, not a measurement.

**This is where our giant-virus section is worth something.** We do not assert either way. We bring
four independent lines on the same cohort: architecture (97.7% bare single domain, no virion
fusion), predicted localisation (0 of 11 of the most lactamase-like representatives have a cleaved
signal peptide, so none can be periplasmic), fold assignment (family VIII esterase 122, DD-peptidase
R61 41, class C 26, class A **0**), and a selection test (K = 1.389, p = 1.7e-4, ω 0.102 against
0.322 for phage). The conclusion — not resistance genes, but not junk either; cytoplasmic enzymes
under tighter constraint than the phage copies — is a third position that neither side of the
dispute has offered, and the host's lack of peptidoglycan is a constraint neither side has used.

Framing recommendation: write the giant-virus section as a methodological answer to this dispute, not
as another entry in it. The argument is "here is what it takes to decide the question for one gene
family", and the ARG controversy is the motivation, not the subject.

---

## 3. Already published — must be cited, must not be claimed

- **Enault et al. 2017, *ISME J* 11:237–247, "Phages rarely encode antibiotic resistance genes: a
  cautionary tale for virome analyses"** (*abstract*). Half of putative β-lactamases in phage
  contigs were rejected for atypical length and/or similarity to tail proteins; one protein
  annotated as a β-lactamase is in fact a tail fibre protein (crediting Cresawn et al. 2015).
  **This is our Tail-protein fusion class, already in the literature.** 1,191 of our loci are that
  family. We must cite this as prior art and position our contribution as the quantitative,
  structure-aware and selection-aware treatment of a phenomenon Enault identified qualitatively —
  never as a discovery. This was already recorded as a constraint on the project and the check
  confirms it.
- **Bobay, Touchon and Rocha 2014, *PNAS* 111:12127–12132, "Pervasive domestication of defective
  prophages by bacteria"** (*secondary*). Prophage genes show **higher** dN/dS than host genes,
  though vertically inherited prophage genes retain a median dN/dS near 0.06. A second PNAS analysis
  reports elevated dN/dS for transposons and prophages across most taxa.

  **Our PF00905 result runs against this.** We find the integrated branches under *intensified*
  purifying selection (K = 1.306, q = 1.5e-3; ω 0.085 against 0.160), not relaxed. That is a more
  interesting claim than agreement would be, and correspondingly more exposed: a reviewer who knows
  the prophage-relaxation literature will attack it, and our own panel F confound — integrated loci
  on longer, better-assembled contigs — is the obvious line of attack. The claim should not be
  pushed harder than the shallow-tier re-fit lets it go.
- Pfam's own annotation notes PF00144 is distantly related to PF00905 and to PF00768 DD-carboxy-
  peptidase, and sits in a clan with PF13354 (*abstract*). A PF00144 hit alone does not establish a
  β-lactamase. Our pipeline already treats it that way; worth one sentence so a reviewer does not
  have to ask.

---

## 4. Apparently unoccupied ground

Searches for each of these returned nothing that does it:

1. **A global survey of serine β-lactamase-like domains across viral metagenomes** with architecture
   classes, localisation and co-option analysis. Nothing found.
2. **Serine-fold β-lactamase / PBP / transpeptidase homologues in giant viruses.** Nothing found.
3. **RELAX, or any dN/dS contrast, on virus-encoded auxiliary genes comparing prophage-borne against
   free-particle lineages.** Nothing found. The nearest is a single free-phage genome whose AMGs all
   have dN/dS below 1 (roseophage vB_DshP-R7L, *secondary*), which is not a stratified comparison.
   The carrier-stratified design of Section 1 appears to be new.
4. **A giant-virus against phage contrast of the same protein family under a selection model.** The
   2026 catalogue does orthologue clustering across giant-virus orders only; it runs no selection
   analysis at all, and makes no phage comparison.

Two caveats on those negatives. Search coverage is not proof of absence, and the Vasquez Methods and
Discussion were read only through a summary — the negatives there should be confirmed against the
PDF and supplement before any "first report" wording goes into the manuscript. **Do not write "the
first" anywhere on the strength of this document.** "We are not aware of" is the defensible form.

---

## 5. Possibly useful, not competing

- Vasquez et al. 2026 reports enrichment of aromatic-degradation and formaldehyde-assimilation
  modules in Algavirales. Our giant-virus copies come out as carboxylesterase-folded cytoplasmic
  enzymes. If any of those modules run through esterases, that is independent support for giant
  viruses carrying cytoplasmic metabolic enzymes of exactly this kind — worth checking in their
  supplement, and a good citation if it holds.
- "Alpha and Omega Classification of β-Lactamase/Transpeptidase-like Superfamily Proteins Based on
  the Comparison of Their Structural Catalytic Cores" (*abstract*). A structural classification of
  the superfamily; potentially a better reference frame for our fold assignments than Pfam clans.
- "V- and VL-scores unveil viral signatures and origins of protein families", *Nat Commun* 2026
  (*abstract*). Scores protein families by how viral they look. Could give an independent handle on
  the bacterial-to-viral direction we infer from the trees.

---

## Sources

- [Rodrigues et al. 2020, Sci Rep — MBL-fold β-lactamase/RNase in giant viruses](https://www.nature.com/articles/s41598-020-78658-8)
- [Yi et al. 2024, Nat Commun — Giant viruses as reservoirs of antibiotic resistance genes](https://www.nature.com/articles/s41467-024-51936-z)
- [Barth 2025, Nat Commun Matters Arising — Giant virus genomes are unlikely to be reservoirs of ARGs](https://www.nature.com/articles/s41467-025-63367-5)
- [Yi, Liang and Li 2025, Nat Commun — Reply to Barth](https://www.nature.com/articles/s41467-025-63370-w)
- [Vasquez et al. 2026, Nat Microbiol — Genomic catalogue of giant viruses](https://www.nature.com/articles/s41564-026-02435-y) ([PMC copy](https://pmc.ncbi.nlm.nih.gov/articles/PMC13524828/))
- [Enault et al. 2017, ISME J — Phages rarely encode antibiotic resistance genes](https://academic.oup.com/ismej/article/11/1/237/7537929)
- [Bobay, Touchon and Rocha 2014, PNAS — Pervasive domestication of defective prophages](https://www.pnas.org/doi/pdf/10.1073/pnas.1405336111)
- [Past and present giant virus diversity through permafrost metagenomics](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9546926/)
- [Roseophage vB_DshP-R7L, BMC Genomics 2025 — AMG dN/dS below 1](https://link.springer.com/article/10.1186/s12864-025-11463-7)
- [Alpha and Omega classification of the β-lactamase/transpeptidase-like superfamily](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12073871/)
- [Kwon et al. 2019, Biomolecules — PsEstA, a family VIII esterase with β-lactamase activity](https://pmc.ncbi.nlm.nih.gov/articles/PMC6995599/)
- [Cea-Rama et al. 2022, FEBS J — crystal structure of a family VIII β-lactamase-fold hydrolase, broad substrate scope](https://febs.onlinelibrary.wiley.com/doi/10.1111/febs.16554)
- [Jeon et al. 2016, SpringerPlus — family VIII carboxylesterase hydrolysing third- and fourth-generation cephalosporins](https://springerplus.springeropen.com/articles/10.1186/s40064-016-2172-y)
- [Mokoena et al. 2011, Appl Environ Microbiol — metagenome-derived carboxylesterase that hydrolyses β-lactams](https://journals.asm.org/doi/full/10.1128/aem.05363-11)
- [V- and VL-scores, Nat Commun 2026](https://www.nature.com/articles/s41467-026-72028-0)
- [In silico serine β-lactamases analysis, Sci Rep 2017](https://www.nature.com/articles/srep43232)
