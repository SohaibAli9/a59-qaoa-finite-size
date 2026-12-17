# Fixed primary conventions

Khan, Boulebnane, Larson and Shaydulin, arXiv:2612.19258v1, equations (1), (2), (5), (56), (57) and Supplement S4. Source snapshot hashes are in `../data/provenance.json`. No source access is needed to replay.

For every ordered tuple I in [n]^q, including repetitions, J_I is an independent N(0,1) variable. Set

    C_n(sigma) = sum_I J_I prod_{i in I} sigma_i / sqrt(q n^(q-1))
    K(x,y) = E[C_n(x) C_n(y)] = (n/q) (sum_i x_i y_i/n)^q
    B = sum_i X_i
    psi = exp(-i beta B) exp(-i gamma C_n) |+>^n
    nu = E[<psi|C_n|psi>]/n

Larger nu is better. Products cancel repeated sites modulo two, but each ordered tuple retains its independent Gaussian coefficient. Even q includes a random identity term. Do not remove it or renormalize away repetitions.

With w=1/n, c=cos(2 beta), s=sin(2 beta),

    P_0,j = delta_j,0
    P_{r+1,j} = (1-(j-1)w)P_{r,j-1} + (j+1)w P_{r,j+1}
    E_d(w) = exp(-gamma^2 (1-(1-2dw)^q)/(q w))
    E_d(0) = exp(-2 gamma^2 d)
    M_j(w) = sum_{d=0}^j binom(j,d)c^(j-d)(-i s)^d E_d(w)
    nu = -(2 gamma/q) Im sum_j P_{q,j}(w) M_j(w)

P_{q,j}(1/n) is the exact probability of j odd-occupancy bins after q throws. Impossible j>n terms are zero and must be omitted before evaluating potentially large unphysical exponentials.

The independent Gaussian configuration sum fixes output z=(1,...,1):

    U_zx = cos(beta)^(n-dist(z,x)) (-i sin(beta))^dist(z,x)
    nu = (1/n) sum_{x,y} U_zx conjugate(U_zy) i gamma
          * (K(z,y)-K(z,x))
          * exp(-gamma^2 (n/q-K(x,y)))

The initial 2^-n weight cancels the 2^n equal output contributions by gauge symmetry. `replay.py` implements both formulas independently, with exact rational interval enclosures for all transcendental evaluations.
