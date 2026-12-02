Finite-depth fidelity in two matched Clifford circuits
====================================================

This archive reproduces Fig. 2 of “How many input spins suffice for qubit recovery in noisy Clifford chains?” A site is counted once after a complete ideal period and before independent depolarization. The exterior is maximally mixed. The ideal inverse and the decoding act after the noisy periods.

Rebuild from an empty directory containing the extracted files. Python 3.10 or later is sufficient for counting. The independent gate check uses a C++17 compiler. Only plotting requires Matplotlib.

    python3 finite_depth.py .
    python3 verify_results.py
    python3 plot_finite_depth.py

The first command writes moderate.csv and dyadic.csv. The second compares two independently implemented spacetime counters and explicitly conjugates the Pauli strings by the circuit gates at moderate depths. The third creates the vector figure finite-depth.pdf and its PNG preview. To redraw Fig. 2 from the supplied tables, run only the third command.

Series and columns
------------------
In the CSV headers, U_H_1 and U_HS_1 denote one input spin in U_H and U_HS, respectively. U_H_3 denotes the specified three-spin code in U_H.

The previous package called these series B1, C1 and B3 in the same order. All numeric records and column positions have been retained. The plotting and verification scripts also accept the previous CSV headers. The integer-counting helpers accept B and C as aliases for U_H and U_HS.
U_H_1 and U_HS_1 start from a single physical input spin with axes X, Z, Y, in that order. U_H_3 uses sites 0, 1 and 2 with P=X0 Z1, Q=Z0 Z2, R=iPQ. Suffix R denotes the product up to its Hermitian phase. Independent-check outputs also call the product R. The nine suffixed columns contain exact accumulated site counts over periods 1 through t. The three unsuffixed columns show Bell fidelities rounded to 12 decimal places. Values displayed as 0.250000000000 or 1.000000000000 can be strictly inside those limits. U_H_1 and U_HS_1 are optimal; U_H_3 is the fidelity attained by this specified code.

Both circuits apply CZ on every bond of length one and two. U_H then applies H to every spin. U_HS applies S followed by H to every spin. The subscript HS is the matrix product H times S, acting from right to left. There is one noise layer per complete period in both circuits, with single-site attenuation exp(-gamma).

moderate.csv gives the whole window T=64, t=64,...,127 with gamma=(ln 64)^2/(32*64^2). At t=80 the weights are (8872,8676,9636), (7746,7590,8348) and (7386,6524,6936). With this noise strength the U_H_1 channel is entanglement breaking while both U_HS_1 and the U_H_3 code exceed 1/2 precisely at integer depths 77 through 82 in the displayed window. At fixed depth 80 the closed interval [0.000122,0.000139] is certified by monotonicity and tests at the endpoints. It is a sufficient interval. The test does not optimize over two-site encoders.

dyadic.csv gives t=T=2^n and gamma=(ln T)^2/T^2, for n=1,...,320. Each row is a different noise calibration. Since the three multipliers decrease with t at fixed T, the U_HS_1 value at t=T excludes separation throughout every previous window with 1<=n<=277. The joint threshold is first met at n=278, t=T. For n=0 the prescribed noise vanishes and the U_H_1 channel is the identity after inversion.

Counting and verification
-------------------------
finite_depth.py uses bit-packed Pauli components in a coordinate moving with the edge of the light cone. It evaluates dyadic blocks via scalar generating functions and combines the two Pauli components using union cardinality. Decimal logarithms and exponentials are widened to enclosing intervals and the remaining arithmetic uses directed rounding for threshold decisions.

verify_gates.cpp independently applies each physical CZ, S and H to fixed site arrays and sums site unions over time. verify_dyadic.py uses bivariate Laurent polynomials in the original spatial frame, sections the pair of component numerators together, and counts the union at the leaves. To export all nine dyadic weights and outward fidelity bounds separately, run:

    python3 verify_dyadic.py --max-n 320 --csv independent-intervals.csv

The finite-depth study uses deterministic integer recurrences. No noise trajectories are sampled.
