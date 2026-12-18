# Extending a saved operator

[Reuse](extension.py) extends a saved Galerkin or refined collocation factor. An unchanged structure can accept new drives directly. For a geometry change with compatible controls, the checkout solver assembles its full continuation matrix once. Only the Schur complement receives a new LU factorization. Changing a wire kernel on a saved wire structure invalidates the old factor and requires a fresh solve. See the [save and restart rules](checkpoints.md#what-gets-reused). The original NEC-2 route retains its historical continuation rules.

The deck adapter checks the method, frequency, ground, mesh and kernel controls and resolves saved loads. The extension compares the original report intervals after GE, including their actual endpoints and incident wires. A new branch can move an old vertex. Switching a ground connection can change the basis with zero added intervals. The numerical indices place all internal wires first, followed by both tangents of each patch. The reported count of added unknowns remains in deck numbering.

## Choosing the changed equations

* Each changed end selects the first or last child of its original interval. Moving an interval changes all its children and the expansions supported on them. With EK, a changed bend or junction can alter the elementary source kernel, including contributions from adjacent expansions.
* In collocation, a change to a source expansion can leave the old test equation intact. [Blocks](../../necneo/kernels/extension.py) replaces just that column. Moving a test or changing its contact can require both a new row and a new column.
* In Galerkin, the same wire basis supplies trials and tests. For each changed index, suppress the old equation and coefficient, append a copy of the updated row and column, copy the corresponding drive, then return the solved coefficient at its original index. This costs two Schur unknowns per changed index. Only the needed matrix slices are gathered.
* A removed patch retains its ID. Constraints remove both old tangential equations and force zero current on that face. Added wires shift all retained patch indices. A new contact includes the wire endpoint and its expansion support.

## Checks

Run `python -m unittest tests.test_solver_extension tests.test_extension` from the checkout. The [tests](../../tests/test_solver_extension.py) compare a single drive and four simultaneous complex drives against a fresh solve. They record calls to the saved factor and check the order of the new LU. For a nine-interval dipole with sixteen internal wire coefficients, four new child segments give the following orders.

| Addition | Refined collocation | Galerkin |
| --- | ---: | ---: |
| Disconnected wire | 4 | 4 |
| Bend at the positive end | 5 | 6 |
| Same bend with EK | 6 | 8 |

Further cases cover a branch that shifts a vertex, connecting and disconnecting a ground image, and both directions of attachment between a wire and the [six-face cube](../../compatibility/patch_join). The removed-face reference solves only the surviving rows and columns.

An unchanged saved block keeps its original quadrature. Adding a thin wire can change the global number of Galerkin quadrature panels in a fresh solve. In a separate twelve-case check on parallel wires at 299.8 MHz, varying wire radii by up to a factor of 100 and using either no cutoff or KH = 0.12, relative solution differences stayed below 2.6 × 10⁻¹². This is evidence for those cases only. Full assembly remains a cost on changed structures, and many simultaneous junction changes can make the Schur complement large.
