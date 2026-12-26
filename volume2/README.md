# Forgotten open questions II

[Read Volume II (PDF, 46 pages)](forgotten_open_questions_II.pdf) · [LaTeX source](source/main.tex) · [Python programs](code/) · [Volume I](../forgotten_open_questions.pdf)

Which chessboards admit a placement of queens unchanged by a quarter turn? Can one of Riemann’s current lines have two inflection points? This second Christmas collection brings together twenty questions from classical mathematics for which our searches through December 2026 found no complete answer. A specialist may know an answer we missed. Please [send a reference or an argument](https://github.com/KokunoYumeto/forgotten-open-questions/issues).

Each entry pairs an AI-transcribed passage in Latin, French or German with an English AI translation. The first pairs Carlo Alfonso Nallino’s Latin translation of al-Battānī (1903) with English translated from Arabic. The next page distinguishes the historical question from any modern extension, explains earlier results and offers a calculation to try. The entries describe their own search limits.

Page 43 follows ten other questions into the later literature. On pages 44–45 a six-square surface shows why the construction suggested by Riemann’s 1865 letter to Prym cannot give every odd-spin surface with two double zeros if the parallelogram holes must be disjoint and embedded. The precise question is modern. Page 46 points to translations and further reading.

## Questions

Each number links to its program. The filenames retain the experiment numbers, which differ from the reading order for questions 11–15.

| | Question | Historical source or inspiration | Field |
|---|---|---|---|
| [1](code/01_spherical.py) | Rational-degree triangles on the sphere | al-Battānī, c. 880 (Latin ed. C. A. Nallino, 1903) | number theory / trigonometry |
| [2](code/02_gauss204.py) | The simplest equivalence of indefinite forms | Carl Friedrich Gauss, 1801 (*Disq. Arith.*, art. 204) | number theory |
| [3](code/03_abel_cf.py) | Degree-two jumps in Abel's continued fraction | Niels Henrik Abel, 1826 (Memoir XI) | algebraic geometry |
| [4](code/04_cyclotomic.py) | The converse of Kummer's lemma on cyclotomic units | Gustav Lejeune Dirichlet, 1847 | number theory |
| [5](code/05_invariants.py) | Minimal generating systems of invariants and covariants | Gotthold Eisenstein, 1847 | invariant theory |
| [6](code/06_cyclotomic_norm.py) | Which cyclotomic rings are norm-Euclidean? | Gotthold Eisenstein, 1850 | number theory |
| [7](code/07_divisors_dickman.py) | How small can *p*(*n*) be for {*n*/*s*} to be uniform? | Gustav Lejeune Dirichlet, 1851; B. Saffari & R. C. Vaughan, 1977 | analytic number theory |
| [8](code/08_nobili_streamlines.py) | Do Nobili's streamlines ever inflect? | Bernhard Riemann, 1855 | PDE / geometry |
| [9](code/09_dirichlet_ellipsoid.py) | Real-analytic non-integrability of Dirichlet's fluid ellipsoid | Gustav Lejeune Dirichlet, 1857 | dynamical systems |
| [10](code/10_riemann_ellipsoids.py) | Global uniqueness of Riemann's fluid ellipsoids | Bernhard Riemann, 1861 (art. 9) | fluid dynamics |
| [11](code/12_gauss_periods.py) | Coinciding Gauss periods modulo a prime | Carl Friedrich Gauss, 1876 (*Werke* II, Nachlass) | number theory |
| [12](code/13_picard_ode.py) | Accessory constants of higher Picard equations | Charles Hermite, 1877–1882 | differential equations |
| [13](code/14_bezoutiant.py) | Self-Bézoutiant inequalities for complex roots | Heinrich Weber, 1895 (*Lehrbuch der Algebra* I) | algebra |
| [14](code/15_davenport_minima.py) | Davenport's conjecture on successive minima | Hermann Minkowski, 1896; Harold Davenport, 1946 | geometry of numbers |
| [15](code/21_gauss_words.py) | Asymptotic growth of realizable Gauss words | Carl Friedrich Gauss, 1844 (pub. 1900, *Werke* VIII) | topology / combinatorics |
| [16](code/16_crosspolytope.py) | Critical determinants of lattice crosspolytopes | Hermann Minkowski, 1904 and 1907 | geometry of numbers |
| [17](code/17_configs_n3.py) | Which configurations *n*₃ have rational coordinates? | Ernst Steinitz, 1910; Branko Grünbaum, 2009 | combinatorics |
| [18](code/18_c4_queens.py) | Quarter-turn symmetric *n*-queens | Wilhelm Ahrens, 1921–1929 (on Gauss's 1850 letters) | combinatorics |
| [19](code/19_quad_torus.py) | Is the 3 × 3 torus the only dependent quad torus? | Georges Fontené, 1904; Ernst Steinitz, 1922 | discrete geometry |
| [20](code/20_steinitz_c0.py) | The sharp constant in *F*³*r* ≥ *c*₀*V*²*s* | Ernst Steinitz, 1928 (§ 12) | convex geometry |

## Reading and computing

From the source folder run `pdflatex main.tex` until the references stabilize, normally three runs. Start with `front.tex` for the guide. Each numbered file contains the extract, the marked omissions, the English and the modern question. Keep the labels and formulas with the passages when translating.

Use Python 3 with NumPy, SciPy and SymPy installed. From the code folder run, for example, `python 18_c4_queens.py`. The scripts print their results. Some searches use floating-point arithmetic and report numerical evidence. For the six-square example run [x4check.py](code/x4check.py). It enumerates the twelve gluings up to relabelling and tests a finite set of directions. The proof for all directions is in the booklet.

## Credits and rights

Gemini 4 Neon (Google, extra high effort) selected and wrote the entries and experiments, found the six-square example and checked the entries in separate readings. Claude Opus 5.6 (Anthropic, medium and max effort) contributed historical readings, the collection of candidate passages and the template for the series. OpenAI Codex (GPT-6.3 Astra, max effort) revised the text and references, checked the computations, and wrote the six-square proof exposition including the odd-spin argument and the separate verification program.

Generated under the coordination of Floris Alderliefste

The entries identify the historical authors, editions and passages. Earlier translations are listed in the [reader](forgotten_open_questions_II.pdf#page=46). All rights we hold in the transcriptions, translations, text, illustrations, programs and typesetting are dedicated under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). The dedication applies only to our contributions.
