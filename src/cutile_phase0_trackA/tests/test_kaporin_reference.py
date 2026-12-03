import numpy as np

from kernels.kaporin_reference import kaporin_block_lowrank
from kernels.metrics import frobenius_rel_error, orthogonality_error


def test_kaporin_reference_low_rank_recovery():
    rng = np.random.default_rng(0)
    m, n, true_r = 128, 96, 16
    U0 = rng.standard_normal((m, true_r))
    V0 = rng.standard_normal((n, true_r))
    A = U0 @ V0.T
    res = kaporin_block_lowrank(A, rank=16, block_rank=8, oversample=8, seed=1, power_steps=1)
    rel = frobenius_rel_error(A, res.U, res.V)
    ortho = orthogonality_error(res.Q)
    assert rel < 1e-5, rel
    assert ortho < 1e-5, ortho


if __name__ == "__main__":
    test_kaporin_reference_low_rank_recovery()
    print("ok")
