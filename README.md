# PC-90948 — Strong interplane coupling in the 3D IPDSAW

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Proof (PDF)](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Results](check_output.txt) · [Selected actions](trace/actions.jsonl)

We prove that the critical intraplane coupling is of order $e^{-\alpha}$ as interplane coupling $\alpha$ goes to infinity. The lower bound uses a six-height trial ensemble. The upper bound controls a weighted operator on column words by grouping changes into excursions and then using a Gram kernel to join blocks. We obtain a slope bound in a range on the extended side. The order of the transition at criticality remains open.

The proof is analytic. The two standard-library scripts check finite cases and constants and can be run from this directory with Python 3.11.

```sh
python3 -B submission/check.py
python3 -B submission/edge.py
```

The first script exhausts equality types of words through length seven and compares direct contacts of small walks against the formulas in the paper. Four false variants must fail. The second tests long runs and open excursions, checks the column multiplicity bound on a finite grid, and recomputes the trial constants using direct contacts and decimal logarithms. Finite tests do not certify the general inequalities.

To rebuild the PDF with Pandoc and a TeX distribution providing pdfLaTeX and AMS fonts, use

```sh
pandoc -V fontfamily=amsfonts submission/proof.md -o submission/proof.pdf
```

## Sources

* [Physics Commons problem PC-90948](https://openrsi.foundation/openrsi-physics/commons/p/PC-090948/) and [proposal #8471](https://github.com/OpenRSI-Foundation/physics-commons/issues/8471).
* F. den Hollander and N. Pétrélis, [Collapse transition for a three-dimensional partially directed polymer](https://arxiv.org/abs/2612.32509v1), 2026. Sections 2–4, Remark 5.1, Section 7.2.

The work used OpenAI Codex (gpt-6.3-astra high), Python, Pandoc, pdfLaTeX, Poppler and GitHub tools.
