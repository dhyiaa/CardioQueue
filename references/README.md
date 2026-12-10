# CardioQueue verified bibliography and journal citation processing

The current MS/SI citations and bibliographies are rendered with **Pandoc 3.9 citeproc** using the unmodified BioMed Central independent CSL parent selected by the BMC Medical Genomics dependent style.

## Editing and rebuilding

`MS.citations.md` and `SI.citations.md` in the parent directory are the citation-aware manuscript sources. They use stable author–year citation keys. `MS.md` and `SI.md` are their readable numbered outputs, subsequently used by the existing Word builder. Edit the citation-aware source for changes that must survive regeneration. If editing a numbered output directly, reconcile it with the citation-aware source before rebuilding.

Run from the repository root:

```sh
python3 main_cardioqueue/code/build_verified_bibliography.py
python3 main_cardioqueue/code/render_citations.py
python3 main_cardioqueue/code/build_docx.py
python3 main_cardioqueue/code/package_bmc_additional_files.py
python3 main_cardioqueue/code/build_current_package_manifest.py
python3 main_cardioqueue/code/verify_package.py
python3 main_cardioqueue/code/check_bmc_format.py
```

Pandoc must be available on PATH or specified by the `PANDOC` environment variable. The implementation also recognizes the session runtime at `/tmp/cardioqueue-citeproc-runtime/pypandoc/files/pandoc`; that temporary installation is not a permanent project dependency. A local installation can use `pypandoc_binary==1.17` (the package used in this session) or a compatible native Pandoc installation supporting `--citeproc`.

The rendering script processes the MS and SI clusters together, with MS citations first, so supplementary citations retain main-paper numbering. It substitutes rendered clusters and the common bibliography without reflowing the article's tables or figures. `--import-numbered` is a one-time migration option using the existing citation registry; it should not be used to import a newly renumbered list without reconciling the registry.

## Verified sources

- `cardioqueue.csl.json`: structured 43-record bibliography.
- `citation_registry.json`: current citation number, stable key, DOI and original metadata source-number mapping.
- `metadata/`: frozen public Crossref and Europe PMC/PubMed responses for the original 33 DOI records, original NeurIPS JSON/BibTeX for CatBoost, the added SHaRe methods preprint and the current prior-art records under `novelty_20261115/`.
- `fulltext_access_audit.json` and `fulltext_claim_checks.json`: access outcomes and targeted evidence locators for 21 cited articles; full articles remain in a temporary local cache.
- `additional_bibliography.json`: three current prior-art preprints used to bound novelty; included in reproducible citeproc builds.
- `novelty_20261115/forty_paper_review.json`: the 40-paper reading corpus, including two contextual journal articles not added to the manuscript.
- `bibliographic_verification.json`: record-specific checks and metadata normalization notes.
- `original_reference_inventory.json`: reference list before citeproc migration.
- `citeproc_bibliography.txt` and `citeproc_run.json`: rendered bibliography and runtime/check details.
- `../analysis/CITATION_ACCURACY_AUDIT_20261115.md`: assessment and bounds of the claim-level check.

All original DOI identities are retained; the added SHaRe methods preprint and official browser identify the source of the 2026Q1 data. Its preprint status and browser access date are explicit. No reference DOI was replaced or invented. Journal issue years are verified against PubMed, article locators are retained when Crossref omits them, and the PubMed consortium-only UniProt byline is preserved. Original author-name Unicode hyphens are normalized to ASCII hyphens so citeproc retains compound given-name initials. Crossref author metadata and PubMed journal abbreviations provide the remaining citation fields.

## Style provenance

Downloaded 15 November 2026 from the official Citation Style Language repository:

- `bmc-medical-genomics.csl`: https://github.com/citation-style-language/styles/blob/master/dependent/bmc-medical-genomics.csl
- `biomed-central.csl`: https://github.com/citation-style-language/styles/blob/master/biomed-central.csl

Both original CSL files are unchanged, including their license notices. The independent parent contains the citation and bibliography formatting rules. Pandoc documentation: https://pandoc.org/MANUAL.html#citation-rendering.

Citation metadata and formatting verification do not establish that every full text was freshly read. The audit distinguishes metadata/identity verification from abstract and targeted full-text checks. Private research records are not involved in this citation workflow.

The current citation-aware SI adds a descriptive 30th supplementary table of observed outcomes on the two score sides. No binary reference label is assigned to still-VUS records.
