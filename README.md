# The list of extremal N=(2,2) elliptic genera is complete

**Arhan Canli** (Quantavane). Preprint, version 1.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

An extremal N=(2,2) theory of central charge c = 6m is a candidate dual of pure N=(2,2) supergravity in three-dimensional anti-de Sitter space. Its elliptic genus
is a weak Jacobi form of weight 0 and index m whose polar part is that of the vacuum.

**Theorem.** Such a form exists exactly for m = 1, 2, 3, 4, 5, 7, 8, 11, 13. It is then unique and has integer coefficients.

**What was known.** Gaberdiel, Gukov, Keller, Moore and Ooguri ([arXiv 0805.4216](https://arxiv.org/abs/0805.4216), 2008) found the nine forms, proved that only finitely many m are possible, settled the odd
case almost completely, and wrote that they strongly believed the list to be complete but had no rigorous proof.

**An earlier proof.** D. Bhattacharjee stated this theorem as proved, with programs and logs, in the public repository [extremal-black-hole-counts](https://github.com/anaxia-research/extremal-black-hole-counts) (Part IV, 22 November 2026), a month before version 1.0 of this paper. We did not know it, and version 1.0 wrongly called ours the first complete written proof that we had found. We have read the description there and not checked the proof.

**What this paper contains.** A separate proof. For even m it has explicit constants: a partition argument for m = 2 mod 4, and a circle-method bound for m = 0 mod 4. If you know other earlier work, please open an issue and it will be credited.

**What it does not say.** The theorem is about elliptic genera. It does not decide whether extremal theories exist, and a theory whose elliptic genus vanishes is not constrained.

## Check it
The finite parts are calculations in exact integers, each done by two programs. Python 3.9 or later; `pip install python-flint`.
```sh
cd programs
python3 scalar_a.py 1200        # scalar conditions for m <= 2400; second program: scalar_b.py 1200
python3 linear_a.py 1 41        # the linear systems; second program: linear_b.py exact 1 41
```
`programs/README.txt` lists all nine programs, what each one proves, and the last line it must print. All run in under a minute.

## Use of AI
AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the
content. Nobody outside the project has checked it yet.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
