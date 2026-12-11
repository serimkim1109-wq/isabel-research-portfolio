# QuantumBio

## From a notebook question to a structural measurement

In October 2026, Isabel asked how to superimpose cryptochromes in three dimensions and whether their flavin cofactors would line up. The structural analysis compares the positions of corresponding atoms across structures. It also measures the solvent-accessible surface of each tryptophan ring within a structure. A rigid rotation changes the viewing angle and preserves this surface area.

The featured comparison follows four tryptophans along the annotated electron-transfer route in fly and pigeon cryptochromes. The letters A–D indicate their order along that route. The numbers after W give each residue’s position in the protein sequence.

| Structure | A | B | C | D |
| --- | --- | --- | --- | --- |
| Fly, 4GU5 | W420 | W397 | W342 | W394 |
| Pigeon, 6PU0 | W395 | W372 | W318 | W369 |

The analysis used a 1.4 Å solvent probe, 3,840 sample points per atom, and the observed protein atoms in chain A together with the selected FAD. Ring gap is the shortest distance between atoms in two successive rings. At site A, the preceding ring belongs to FAD. Both measures describe the deposited coordinates. The structural protocol also records how changing alignment anchors and including other atoms in the crystal affects the comparison.

[Eight featured measurements](../docs/tryptophan-measurements.csv) · [Full measurement protocol](structure/PROTOCOL.md) · [Fly coordinate record](https://www.rcsb.org/structure/4GU5) · [Pigeon coordinate record](https://www.rcsb.org/structure/6PU0)

## Can a model reproduce a simulated yield?

A November notebook question asks whether the radical-pair yield could be predicted “without doing the simulation.” A reduced spin model supplied an answer against which a faster predictor could be checked. The benchmark contained 3,500 parameter sets at nine magnetic-field strengths, giving 31,500 simulated records. The nine records for each parameter set stayed together when splitting the data so the predictor had to generalize to new parameters.

Two archived model modules are included here. The spin model calculates the probabilities of singlet reaction, triplet reaction, and escape. The kinetic model asks whether different reaction rates can give the same product curve. One numerical test checks whether the three spin outcomes sum to one. Another constructs two rate combinations with matching product curves and different survival times. Output from either model is conditional on its assumptions. Neither model supplies an experimentally measured yield for the structures above.

[Handwritten question](../docs/benchmark-notebook.jpg) · [Spin model](src/spin_model.py) · [Kinetic model](src/kinetic_model.py) · [Numerical tests](tests/)

## Reproduce the comparison

Use Python 3.12. Run these commands from the top of the repository. The structural analysis reads the six included PDB records and the archived residue map, and writes a table named site_measurements.csv in the output directory.

```console
python -m pip install -r quantumbio/requirements.txt
python quantumbio/structure/analyze_terminal.py --source quantumbio/structure/input --out quantumbio-output
python -m unittest discover -s quantumbio/tests -v
```

In the output table, filter the **pdb** column to **4GU5** and **6PU0**, and compare **ring_SASA_A2** and **preceding_ring_gap_A** with the featured CSV. The table preserves extra digits so the rounded display values can be checked.

## Sources and contributions

The notebook excerpt documents Isabel’s question. The project archive credits AI assistance in implementing and checking the scientific software. This repository contains the structural workflow and selected model modules. The portfolio edition and its JavaScript chart were assembled with AI assistance.

Coordinate data are redistributed from the Protein Data Bank. The two fly entries represent structures of the same protein. The additional entries support comparison across structures and analysis settings. [4GU5](https://www.rcsb.org/structure/4GU5) · [4K03](https://www.rcsb.org/structure/4K03) · [6PU0](https://www.rcsb.org/structure/6PU0) · [6PTZ](https://www.rcsb.org/structure/6PTZ) · [3CVV](https://www.rcsb.org/structure/3CVV) · [1DNP](https://www.rcsb.org/structure/1DNP)

The spin calculation uses the Haberkorn formalism. Source modules document units, synthetic parameters, and the scientific work on which the calculations draw. [Haberkorn (1976)](https://doi.org/10.1080/00268977600102851) · [Wong et al. (2021)](https://doi.org/10.1098/rsif.2021.0601)
