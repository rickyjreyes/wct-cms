"""Exact rewriting of the ring's Hermitian matrices as real symmetric ones, and a factorisation with less fill. Neither changes a level or a pivot sign."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu


def lu(A):
    """Elimination order for symmetric matrices: same solution, less fill than the default."""
    return splu(sp.csc_matrix(A), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=.001, options=dict(SymmetricMode=True))


def phases(K):
    """Diagonal D of ones and i such that D* K D is real; None if there is none. Needs every entry purely real or purely imaginary."""
    c, n = sp.coo_matrix(K), K.shape[0]
    if np.minimum(np.abs(c.data.real), np.abs(c.data.imag)).max() > 0:
        return None
    im = np.abs(c.data.imag) > np.abs(c.data.real)
    a, b = np.r_[c.row, c.row + n], np.r_[c.col + n * im, c.col + n * ~im]                # two copies of the graph; an imaginary entry leads to the other copy
    lab = connected_components(sp.csr_matrix((np.ones(len(a)), (a, b)), shape=(2 * n, 2 * n)), directed=False)[1]
    return sp.diags(np.where(lab[:n] > lab[n:], 1j, 1.)) if (lab[:n] != lab[n:]).all() else None


def real(*Q):
    """The matrices with the phases of the first one removed. Raises if one stays complex."""
    D = phases(Q[0])
    if D is None:
        raise ValueError("no real form")
    Q = [sp.csc_matrix(D.conj() @ q @ D) for q in Q]
    if max(np.abs(q.data.imag).max() for q in Q) > 0:
        raise ValueError("no common real form")
    return [q.real for q in Q]
