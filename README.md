# Forgotten open questions

Twenty questions that classical mathematicians left open, from the Nine Chapters (with Liu Hui, 263) to Ernst Steinitz (1927–1928), and that nobody has answered as far as we found. We did not try to solve them—only to check whether an answer was already known and give a small starting handle. A present for Christmas 2026, for whoever would like to take one up.

Each question has two facing pages in [the booklet](forgotten_open_questions.pdf). On the left the authors speak as they wrote it—in their original language (classical Chinese, Latin, German, French, or English) and wording, with our English translation beside it and a note on their terms. On the right stand the question in the terms of today, what has happened since, something to try on a first evening, and where we looked. At the end come ten questions of the same kind that have been answered since.

## The questions

| | Question | Asked by | Field |
|---|---|---|---|
| 1 | Five families at one well | The Nine Chapters, with Liu Hui's commentary, 263 | number theory |
| 2 | The tetrahedron that becomes a cube | Liu Hui, 263 | geometry |
| 3 | The shortest string around n canes | Qin Jiushao, 1247 | discrete geometry |
| 4 | When has t² − Du² = 4 a solution in odd numbers? | Carl Friedrich Gauss, 1801; Gotthold Eisenstein, 1844 | number theory |
| 5 | What fraction of negative determinants are irregular? | Carl Friedrich Gauss, 1801 | number theory |
| 6 | The tetrahedron in the mirror | Christian Ludwig Gerling and Carl Friedrich Gauss, 1844 | geometry |
| 7 | Chebyshev's second assertion on the race of the primes | Pafnuty Chebyshev, 1853; Edmund Landau, 1909 | number theory |
| 8 | The electric charge on a cube | Gustav Lejeune Dirichlet, told by Heinrich Weber, 1897 | potential theory |
| 9 | Heat that flows with two parameters | Bernhard Riemann, 1861; Heinrich Weber, 1892 | differential geometry |
| 10 | Which a² + 1 have only small prime factors? | Carl Friedrich Gauss, printed 1863 and 1918 | number theory |
| 11 | The end of a cylinder | James Clerk Maxwell, 1873 | mathematical physics |
| 12 | Transitive groups in polynomials and exponentials | Sophus Lie and Friedrich Engel, 1893 | Lie theory |
| 13 | Building a configuration point by point | Ernst Steinitz, 1894 | combinatorics |
| 14 | Packing octahedra | Hermann Minkowski, 1904 and 1907 | discrete geometry |
| 15 | A cosine polynomial that is never negative | Edmund Landau, 1909 | analysis |
| 16 | How many configurations can be drawn? | Ernst Steinitz, 1910 | combinatorics |
| 17 | Functional equations for finite polylogarithms | Ferdinand Georg Frobenius, 1910; Dimitry Mirimanoff, 1905 | number theory |
| 18 | The walk that stays near home | Ernst Steinitz, 1913 | convex geometry |
| 19 | Which subgroups have finitely generated invariants? | Emmy Noether, 1923 | algebra |
| 20 | The best prism, and whether there is one | Ernst Steinitz, 1927 and 1928 | convex geometry |

## Solved it, or know who did?

Please [open an issue](https://github.com/KokunoYumeto/forgotten-open-questions/issues). A question that has been answered moves to the list of answered questions, with the name of whoever answered it or told us.

## How it was made

We have been transcribing and translating classical works of mathematics, original and English ([the editions](https://openmaths.org/historical/)). A program took 4,664 passages out of the English of 58 of these works: places where an author says that something is unproved, unknown or left to others. Gemini 4 Neon (Google) read all of them and looked for later answers to the questions that seemed open: in the literature, on the web, in the collections of problems solved in 2026 and in our own results. Readers of Claude Opus 5.6 (Anthropic) went through the Chinese, Arabic and Japanese works and some others from the first page to the last.

The pages were written by Claude Opus 5.5, Claude Opus 5.6 and Gemini 4 Neon. Each was read against its sources by another model, or by a fresh instance of the same model, that had not written it. All twenty questions were also checked against our 10 December 2026 copy of the Left to Solve catalogue (56,378 problems): none appears there as such, though close relatives do (Kurepa's conjecture, Chebyshev's bias in general, Størmer numbers, and roundest polyhedra; the live site was checked only for the Steinitz questions). **No mathematician has checked these pages.** A search can miss an answer, above all one that stands under another name, and some of these questions may be better known to specialists than we realized; every right page says where we looked and what we could not read.

## Files

- `forgotten_open_questions.pdf`: the booklet; in a viewer the two pages of a question stand side by side.
- `source/`: the LaTeX (pdfLaTeX), beginning with `main.tex`.
- `code/`: the programs of the pages, named by the page they belong to.

## Rights

This repository was made by AI and is therefore [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). The authors' own words and the pictures of their printed pages are in the public domain; short quotations from later papers remain their authors'. The shapes of the Chinese characters in `source/glyphs.tex` come from the font Noto Serif CJK and remain under the SIL Open Font License 1.1 (whose full text stands at the head of that file), not under CC0.

Generated under the coordination of Floris Alderliefste.
