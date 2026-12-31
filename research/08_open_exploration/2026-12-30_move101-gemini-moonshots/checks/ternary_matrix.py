from itertools import combinations, product
import numpy as np

S5 = (-2, -1, 0, 1, 2)
THETA = 2.0 * np.pi / 7.0
U = 1.0 / (2.0 * np.cos(np.pi / 7.0))
C_SPLIT = 1.0 / 40.0
Q = 199.0 / 200.0
TOL = 1e-11


def mod7_sym(k: int) -> int:
    return ((k + 3) % 7) - 3


W_ALL = {j: max(0.0, (1.0 + 2.0 * U * np.cos(j * THETA)) / 7.0) for j in range(-3, 4)}
W_S5 = np.array([W_ALL[j] for j in S5], dtype=float)
T = 1.0 / W_ALL[0]
R1 = W_ALL[1] / W_ALL[0]
K = 4.0 * (1.0 + R1)


def d_entry(j: int) -> float:
    z = np.exp(1j * THETA * j)
    p = (z - 1.0) * (z - np.exp(-1j * THETA))
    pt = (z - 1.0) * (z - np.exp(1j * THETA))
    wj = W_ALL[j]
    w_prev = W_ALL[mod7_sym(j - 1)]
    w_next = W_ALL[mod7_sym(j + 1)]
    return (
        1.0
        + C_SPLIT * (abs(p) ** 2) * (wj - w_prev) / (wj + w_prev)
        + C_SPLIT * (abs(pt) ** 2) * (wj - w_next) / (wj + w_next)
    )


D_MAP = {j: d_entry(j) for j in S5}


def is_separated(code: list[tuple[int, ...]]) -> bool:
    for a, b in combinations(code, 2):
        if all(abs(mod7_sym(x - y)) <= 1 for x, y in zip(a, b)):
            return False
    return True


def v_word(word: tuple[int, ...]) -> np.ndarray:
    v = np.array([1.0 + 0.0j])
    idx = np.array(S5, dtype=float)
    for x in word:
        vx = np.sqrt(W_S5) * np.exp(1j * THETA * idx * x)
        v = np.kron(v, vx)
    return v


def code_projection(code: list[tuple[int, ...]]) -> np.ndarray:
    V = np.column_stack([v_word(w) for w in code])
    gram = V.conj().T @ V
    assert np.allclose(gram, np.eye(len(code)), atol=TOL, rtol=0), "Gram matrix not orthonormal"
    return V @ V.conj().T


def shift_average(code: list[tuple[int, ...]], n: int, shifts: tuple[int, ...]) -> np.ndarray:
    dim = 5 ** n
    W = np.zeros((dim, dim), dtype=complex)
    all_shifts = list(product(shifts, repeat=n))
    for s in all_shifts:
        shifted = [tuple((w[i] + s[i]) % 7 for i in range(n)) for w in code]
        W += code_projection(shifted)
    W /= len(all_shifts)
    return 0.5 * (W + W.conj().T)


def check_code(label: str, code: list[tuple[int, ...]], n: int, shifts: tuple[int, ...] = (0, 1, 2)) -> dict:
    assert is_separated(code), f"{label} is not separated in C7^{n}"
    M = len(code)
    W = shift_average(code, n, shifts)
    lam = float(np.linalg.eigvalsh(W).max())

    ratio = M / (T ** n)
    upper_exp = ratio ** (1.0 / 800.0)

    weights = np.array([sum(xi != 0 for xi in idx) for idx in product(S5, repeat=n)], dtype=int)
    diag_A = np.sqrt(ratio) * (K ** weights)
    diag_B = Q ** weights
    diag_D = np.array([np.prod([D_MAP[xi] for xi in idx]) for idx in product(S5, repeat=n)], dtype=float)

    min_A = float(np.linalg.eigvalsh(np.diag(diag_A) - W).min())
    min_B = float(np.linalg.eigvalsh(np.diag(diag_B) - W).min())
    min_D = float(np.linalg.eigvalsh(np.diag(diag_D) - W).min())

    return {
        "label": label,
        "n": n,
        "M": M,
        "ratio": ratio,
        "lam": lam,
        "upper_exp": upper_exp,
        "min_A": min_A,
        "min_B": min_B,
        "min_D": min_D,
        "ok": (
            ratio - TOL <= lam <= upper_exp + TOL
            and min_A >= -TOL
            and min_B >= -TOL
            and min_D >= -TOL
        ),
    }


def all_one_coord_codes() -> list[list[tuple[int, ...]]]:
    codes = []
    for r in range(1, 4):
        for comb in combinations(range(7), r):
            code = [(x,) for x in comb]
            if is_separated(code):
                codes.append(code)
    return codes


def main() -> None:
    print(f"T = {T:.8f}, K = {K:.6f} (< 29/4 = {29/4:.2f}), q = {Q:.4f}")
    print("d_j:", {j: round(D_MAP[j], 6) for j in S5})

    # 1. All separated one-coordinate codes (all 28 non-empty independent sets in C7)
    one_coord = all_one_coord_codes()
    res_1 = [check_code(f"n1_M{len(c)}_{[x[0] for x in c]}", c, n=1) for c in one_coord]
    assert len(res_1) == 28 and all(r["ok"] for r in res_1)
    print(
        f"\n[n=1] All {len(res_1)} separated codes PASS | "
        f"min eig(A-W)={min(r['min_A'] for r in res_1):.3e}, "
        f"min eig(B-W)={min(r['min_B'] for r in res_1):.3e}, "
        f"min eig(D-W)={min(r['min_D'] for r in res_1):.3e}"
    )
    # 2. Hand-constructed non-product length-two code: {(x, 2x mod 7) : x in Z_7}, M=7 (prime)
    non_prod = [(x, (2 * x) % 7) for x in range(7)]
    r_np = check_code("non_prod_n2_M7", non_prod, n=2)
    assert r_np["ok"]
    print(
        f"\n[n=2 non-product] M={r_np['M']}: M/T^2={r_np['ratio']:.6f} <= "
        f"lam={r_np['lam']:.6f} <= (M/T^2)^(1/800)={r_np['upper_exp']:.6f} | "
        f"min eig(A-W)={r_np['min_A']:.3e}, min eig(B-W)={r_np['min_B']:.3e}, "
        f"min eig(D-W)={r_np['min_D']:.3e}"
    )

    # 3. Product of triples {0, 2, 4}^2: ternary vs binary shift average control
    prod_triples = [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)]
    r_tern = check_code("prod_triples_ternary", prod_triples, n=2, shifts=(0, 1, 2))
    r_bin = check_code("prod_triples_binary", prod_triples, n=2, shifts=(0, 1))
    assert r_tern["ok"]
    assert abs(r_bin["lam"] - 1) < TOL and not r_bin["ok"]
    print("Product control, binary and ternary norms", r_bin["lam"], r_tern["lam"])


if __name__ == "__main__":
    main()
