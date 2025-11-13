from math import ceil


def restrict_once(G, v):
    """
    将 UOV 实例 (G, v) 按 K(v) 做一次限制：
    - 输入: G 为长度 m 的矩阵列表，每个为 n×n；v 为长度 n 的向量
    - 输出: (G_hat, v_hat, B)
      G_hat: 维度从 n 降至 n-m 的受限公钥矩阵列表
      v_hat: 在新维度中的向量坐标（v = sum_i v_hat[i] * B_i）
      B: K(v) 的基矩阵，形状 (n-m)×n，行空间 = K(v)
    """
    m = len(G)
    n = G[0].nrows()
    FF = G[0].base_ring()
    charac = FF.characteristic()

    # 构造 J = [ v * g for g in G ]，形状 m×n
    J = matrix([ vector(v) * g for g in G ])

    # K(v) 的基：J 的右核
    B = matrix(J.right_kernel().basis())  # (n-m)×n

    # 受限到 K(v)
    G_hat = []
    for g in G:
        ghat = B * g * B.transpose()
        if charac == 2:  # 偶特征需对称化
            ghat = ghat + ghat.transpose()
        G_hat.append(ghat)

    # 将 v 表示为 B 的行空间坐标：B^T * λ^T = v^T
    v_hat = (B.transpose()).solve_right(vector(v))  # 长度 n-m

    return G_hat, v_hat, B

def restrict_by_leaked_vectors(G, V, verbose=False):
    """
    使用多个泄漏向量 V = [v1, ..., v_beta] 的右核交集一次性降维：
    - 构造每个泄漏向量对应的 J_i = [ v_i * g for g in G ]，形状 m×n
    - 将所有 J_i 纵向堆叠为 J_stack，形状 (beta*m)×n
    - 计算 J_stack 的右核作为公共约束子空间的基 B_intersect，维度约为 n - beta*m
    - 将 G 限制到该子空间得到 G_hat
    - 选择一个泄漏向量（默认取 V[0]）投影到新坐标得到 v_hat
    返回: (G_hat, v_hat, [B_intersect])
    """
    m = len(G)
    n = G[0].nrows()
    FF = G[0].base_ring()
    charac = FF.characteristic()

    if len(V) == 0:
        raise ValueError("V must contain at least one leaked vector in O.")

    # 构造 J_stack：将所有 J_i 的行按顺序纵向堆叠
    rows = []
    for v in V:
        J_i = matrix([ vector(v) * g for g in G ])  # m×n
        rows.extend(J_i.rows())
    J_stack = matrix(F,F rows)  # (beta*m)×n

    # 交集子空间的基：J_stack 的右核
    B_intersect = matrix(J_stack.right_kernel().basis())  # r×n，r ≈ n - beta*m

    # 限制到交集子空间
    G_hat = []
    for g in G:
        ghat = B_intersect * g * B_intersect.transpose()
        if charac == 2:
            ghat = ghat + ghat.transpose()
        G_hat.append(ghat)

    # 选择一个泄漏向量并映射到新坐标系
    v0_hat = (B_intersect.transpose()).solve_right(vector(V[0]))

    if verbose:
        print(f"[multi-leak restrict] n -> {G_hat[0].nrows()} (from {n}), m = {m}, beta = {len(V)}")

    return G_hat, v0_hat, [B_intersect]

def restrict_until(G, v, stop_ratio=3, max_rounds=None, verbose=False):
    """
    反复按 K(v) 降维，直到 n < stop_ratio * m（默认 3m）。
    返回最终 (G_final, v_final, B_list)，其中 B_list 记录每轮的基变换。
    """
    m = len(G)
    n = G[0].nrows()
    B_list = []
    rounds = 0

    while n >= stop_ratio * m and (max_rounds is None or rounds < max_rounds):
        G, v, B = restrict_once(G, v)
        B_list.append(B)
        n = G[0].nrows()
        rounds += 1
        if verbose:
            print(f"[round {rounds}] n={n}, m={m}")

    return G, v, B_list

def attack(G,v) :
    """ 
    This function is the one that completes the attack.

    Given G a set of m quadratic forms admitting a common totally isotropic subspace O
    of dimension at least (n-m)/2, and v in O, find a basis of O as a whole.
    """
    m = len(G) 
    J = matrix([v*g for g in G]) 
    B = matrix(J.right_kernel().basis())
    B2 = []
    charac = G[0].base_ring().characteristic()
    for g in G :
        ghat = B*g*B.transpose()  #restriction of G to the kernel of J
        if charac == 2 :
            ghat = ghat + ghat.transpose()
        for b in ghat.kernel().basis() :
            if len(B2) == 0 or b not in span(B2) :
                B2.append(b)
        if len(B2) == m :
            break
    B3 = matrix(B2)
        
    C = B3*B

    return C

def lift_to_original(X_hat, B_list):
    """
    将受限空间中的坐标/基提升回原始空间。
    - X_hat: 受限空间中的行向量（长度 n_final）或行向量构成的矩阵（r × n_final）
    - B_list: 每轮限制的基矩阵列表 [B1, B2, ..., Bt]，其中
      B_i 形状为 (n_i × n_{i-1}), 行空间为 K(v_{i-1})
    返回: 原始空间中的行向量或矩阵（列数为 n_0）
    """
    if not B_list:
        return X_hat

    # 复合基：B_comp = B_t * ... * B_2 * B_1
    B_comp = B_list[-1]
    for B in reversed(B_list[:-1]):
        B_comp = B_comp * B

    # 提升
    if hasattr(X_hat, "nrows"):  # 是矩阵
        return X_hat * B_comp
    else:  # 视作行向量
        return vector(X_hat) * B_comp

if __name__ == "__main__":
    
    beta = 10
    q, m = 64, 20
    v_dim = 20*beta  # 秘密子空间维度（原脚本将其命名为 v，这里更明确）
    n = m + v_dim
    alpha = n/m
    assert beta >= ceil(alpha - 2 + 0.5)
    
    load("UOV.sage")
    print('Parameters : q=', q, ' m=', m, ' v=', v_dim, ' n=', n, ' alpha=', alpha, 'beta=',beta)
    print('Key Generation')
    (A,F), G = KeyGen(q, m, v_dim)
    print('Query the oracle for beta vectors in O.')
    V = [oracle(A,F) for _ in range(beta)]

    # 使用多个泄漏向量一次性降维到交集子空间，适配 Very Unbalanced 情况
    GG, vv, B_list = restrict_by_leaked_vectors(G, V, verbose=True)

    print(f"Original instance INFO")
    print(f"Original n={n}")
    print(f"Original m={m}")
    print(f"beta={beta}, expected n'≈n-beta*m={n - beta*m}")

    print(f"Restricted to n={GG[0].nrows()}")
    print(f"Restricted to m={len(GG)}")

    C = attack(GG, vv)              # C: r × n_final
    C_orig = lift_to_original(C, B_list)
    Result = (V[0] in span(C_orig))
    print(f"Result : {Result}")

    v_lift = lift_to_original(vv, B_list)
    print(f"v_lift in span(C_orig) : {v_lift in span(C_orig)}")   # 应为 True（数值误差除外）
    

