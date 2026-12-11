# Isabel Kim | Research and design

What can a protein structure tell us about a reaction to light? QuantumBio follows that question from a sketch in Isabel’s notebook to measurements anyone can reproduce from deposited coordinates.

![Four labeled tryptophan rings on the path from FAD through pigeon cryptochrome 4](docs/pigeon-cry4.png)

## QuantumBio · Following the fourth tryptophan

Isabel’s October 2026 notebook asks, “Would flavin also align?” Flavin adenine dinucleotide (FAD) is the light-absorbing cofactor in these proteins. Aligning structures around it gives the comparison a common starting point. A separate calculation asks how much of each tryptophan ring a solvent probe can reach.

| Structure | Third ring, accessible area | Fourth ring, accessible area | Gap from third ring to fourth |
| --- | ---: | ---: | ---: |
| Fruit fly cryptochrome, 4GU5 | W342 · 0.06 Å² | W394 · 20.74 Å² | 3.48 Å |
| Pigeon cryptochrome 4, 6PU0 | W318 · 3.21 Å² | W369 · 6.52 Å² | 3.78 Å |

The two structures have similar gaps at the last step. In the fly structure, far more of the fourth ring is exposed. That difference gives a reason to examine the atoms surrounding the ring. Testing whether exposure affects reaction yield requires experimental measurements.

[Read the QuantumBio methods and run the code](quantumbio/) · [Inspect all eight observations](docs/tryptophan-measurements.csv) · [See the handwritten benchmark question](docs/benchmark-notebook.jpg)

## Projects

| Project | Date completed (mm/yyyy) | Platform or language | Project materials |
| --- | --- | --- | --- |
| QuantumBio · Cryptochrome geometry and radical-pair models | n/a (ongoing, featured analyses from 11/2026) | Python, NumPy, SciPy, pandas | [Source code, data, and tests](quantumbio/) |
| Hand-development genomics · Penetrance and symbrachydactyly | n/a (summer 2025) | Machine learning, implementation language unrecorded | [Project description](hand-genomics/) |
| ExploraVision · NURFUS, a proposed chronic-pain imaging system | 02/2026 (team proposal) | Engineering design paper | [Design decisions and Isabel’s role](exploravision/) |

Isabel’s handwritten questions document her research direction. The QuantumBio analysis software and the portfolio presentation were prepared with AI assistance. The hand project is documented in Isabel’s contemporary research statement. NURFUS was a three-person team project.

The interactive edition is included in [docs](docs/). Open its index.html in a browser after downloading the repository, or publish the docs folder with GitHub Pages.
