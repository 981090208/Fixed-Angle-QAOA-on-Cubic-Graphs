# Arithmetic and coverage checks

The two computations here are part of the same project. They share the rational reference and the 123 transfer coefficients. The second calculation of the local probabilities uses the exported representatives. It checks their orbit coverage and recomputes the classical terms. The second global calculation uses the same Fourier polynomial and subdivision paths, with a separate arithmetic implementation. The finite-field identity check starts from spin histories.

Run these checks together with [verify.py](../verify.py). The [research note](../docs/fixed-angle.pdf) defines the symbols.

## Enumeration and classical terms

The program second_d.py chooses a vertex with residual degree, chooses its neighbors in the same shell, and recursively fills its remaining degree with nonempty masks for the new outer vertices. Identical outer masks can repeat. Edges inside a labeled shell cannot repeat. On the 123 parent types, the imported extensions are canonicalized first by internal edges and then by sorted outer masks under the stabilizer of the first choice. The orbit sizes sum to the independently counted number of labeled extensions for each parent. In total there are 76,999,584 extensions and 930,449 representatives.

The C program counter.c reconstructs adjacency, counts six-cycles, evaluates the line-graph transfer and counts nonbacktracking walks with weights 16, 8, 4 and 1. The weighted number of uncut edges is minimized over internal colors by a Walsh transform, with each outer vertex minimized independently conditional on the colors of the second shell. The intermediate values are compared term by term.

## Direct circuit evaluation on each parent

Let A contain the root endpoints and their neighbors. Let B be the second shell, with a = |A| and b = |B|. Write M = 2^a, N = 2^b and D = MN. For each input string x on B, initialize a uniform normalized vector on A. Apply the first cost phase on edges incident on A, then the first mixer on A and B. Apply the second cost phase on edges incident on A and its mixer on A. Finally apply the cost phase for edges touching the root endpoints and the mixer on A. Denote the resulting unit column by u_x. The extra mixers on neighbors in the last step commute with the measured observable.

For a graph H within B and outer neighbor masks S, the root correlator is

    (1/N) sum_{x,y} Re[ <u_x|Z_0 Z_1|u_y> exp(-i gamma_1 (C_H(y)-C_H(x))) ]
                      times product_S cos(gamma_1 sum_{i in S}(x_i-y_i)),

where the product is inside the sum. The code in qint.c accumulates by ternary difference vector. It propagates columns forward instead of using the contraction in the first implementation.

## Direct bound on error

Let Q = 2^54. The integer ratios and integer square roots in strict.py give each real coefficient to within 1/Q. A phase block or a one-qubit mixer block has operator norm error at most 4/Q. The norm error in rounding a full column is at most 2 sqrt(D)/Q. Starting below sqrt(M)/Q, the error e after the next operation is bounded by

    (1 + 4/Q) e + (4 + 2 sqrt(D))/Q.

There are at most 3 + (a+b) + a + a = 29 operations. Since M <= 64 and D <= 16,384, the final column error is less than 7,800/Q. An inner product and one complex rounding step cost at most (2 x 7,800 + 7,800^2/Q + 2)/Q. The extra internal phase and its rounding bring the error per real term below 15,620/Q.

A group of k pairs has exact magnitude at most k. For each of at most 16 outer cosines the existing error is preserved or reduced and the added error is at most (k+1)/Q. Summing all groups, dividing by N, and rounding gives a correlator error smaller than

    [N (15,620 + 16) + 16 x 3^b/N + 1] / Q < 4,300,000 / Q.

The cut probability has half this error. An inner product has partial sums bounded by 2 x 16,384 x (Q+10,000)^2 < 2^127. Each group contains at most 256 ordered pairs, so its real sum has magnitude below 257Q < 2^63. The final inequality is checked with arbitrary precision. If R is the stored correlator, d is the uncut cost, and v is the transfer numerator, the test is

    50,000 (Q - R - 4,300,000) + Q (500 d - v) >= 79,377 Q.

The smallest corrected lower bound over ordinary types exceeds 0.79377, on type 929606. The K4 and tree values are handled separately.

## Exact Fourier identity

The first polynomial is built from the paired-spin recursion in the note. The unrestricted convolution in tree/unsplit.py uses the same native convolution kernel but retains the full mixer frequency range until the end. The second calculation in audit/test/treegrid.py and treegrid.c works directly with the circuit recursion over finite fields.

The a priori bandwidths in the first five coordinates are (29, 7, 13, 3, 4). The costs can change by at most 29 and 13 edges in the first two pulses. At the final pulse a Y on one root spin changes at most three cut indicators. Flipping both changes at most four. The two mixers have 14 and 6 relevant spins. Global spin-flip symmetry restricts the mixer frequencies to multiples of four in the original beta variables. The grids of orders (60, 15, 28, 7, 9) separate the frequencies in every coordinate.

After multiplying by 2^70 all coefficients are Gaussian integers. The density matrix supplies 30 powers of two, and the ket and bra mixer factors supply 28 and 12. Simultaneous reversal of all angles makes the ZZ and YY coefficients real and the ZY coefficients purely imaginary. Each complex coefficient has magnitude at most one by Fourier inversion. The grid calculation checks each of the three entries at 1,587,600 points for each of three distinct primes, using a fourth root of unity for the imaginary unit. The prime product exceeds 2^71. Invertibility of the discrete transforms and the coefficient bound therefore imply equality over the integers, including at every zero coefficient.

## Continuous tree maximization

The programs angle.py and angle.c read the Fourier polynomial, the reference setting, and the paths to the leaves. They reconstruct the rational reference value and transform each of the 64 charts. In this section Q = 2^59. The common Fourier denominator 2^56 divides Q.

The complex control numerators are reconstructed by binomial expansion of the chart identity on p. 4 of the [research note](../docs/fixed-angle.pdf). Each integer dot product is divided by the positive denominator once. If a transform row has absolute sum at most rho after division, counting real and imaginary parts, an incoming error e in grid units becomes at most rho e + 1. The axes are transformed in order 1, 3, 2, 5, 4.

In degree n, left subdivision uses binom(n-j,i-j) 2^(n-i) for j <= i. Right subdivision uses binom(j,i) 2^i for j >= i. After multiplication by exact parent denominators, the normalized weights are nonnegative and sum to one. Rounding each weight down on the grid and applying a truncated dot product adds at most 51 x 10 + 1 units, since each entry is bounded by 10Q. The largest error budget at a leaf is 535,172/Q. For a 2 by 2 matrix with componentwise error e, the diagonal shift used to test a bound u is floor((2u-1)Q) - 2e.

The tree paths are checked for complete coverage. The lower exclusion threshold removes 1,112 leaves. For the remaining six, the higher threshold and the circular distances are checked separately, including the final mixer from all four corners of the control rectangle. This preliminary step alone bounds the change of an edge probability by 0.0012. Each of the six individual coordinate displacements is at most 0.000125. The latter is the input to the stationary-point argument. The transform row norm before division is checked below 2^64. The products 10Q x 2^64, 10Q^2 and (11Q)^2 fall within signed 128-bit range.

## Stationarity at the tree optimum

The six boxes place every maximizing representative in the ball of radius 1/2000. The program audit/test/stationary.py checks the link to the Fourier data and the two covers. Rational derivatives and a fourth-derivative bound give a Hessian variation of at most 0.01025. The inverse row norm at the center is below 22. Stationarity therefore places all six coordinates within 3e-7 of the reference. Multiplying by 17.2 gives a uniform edge-probability error below 6e-6. This is Eq. (2) of the research note.

The script audit/test/tree_jets.py differentiates the gates directly in each spin history before performing the sums. It compares the value and all mixed derivatives of total order at most three to the Fourier calculation as rational numbers. It uses principal minors and cofactors to verify the Hessian and inverse row norm.
