Manuscript build tools (used by the authors to produce the Word manuscript and the Supplementary Information).
manuscript_src.tex  text with citation keys and supplementary cross-reference keys
build_manuscript.py resolves citations (Nature style, order of first citation), cross-references and tables (via tables.py)
to_docx.py          pandoc conversion with native Word equations, line and page numbers, author-action highlighting
tables.py           generates every main and supplementary table from ../08_Analysis_outputs (set STAGE2_JSON, STAGE1_JSON)
supp_build.py       assembles the Supplementary Information (Stage 1 tables reused from the traced Stage 1 supplement)
supplementary_generated.tex  the compiled supplement source (pdfLaTeX)
Paths inside build_manuscript.py, to_docx.py and supp_build.py point to the authors' working folders; edit them before reuse.
