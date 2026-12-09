# ==============================================================================
# Кватерніонне відображення Гопфа (S^7 -> S^4_{1/2}), локальні обчислення
# ==============================================================================
restart:
with(LinearAlgebra):

# ------------------------------------------------------------------------------
# Додаткові функції
# ------------------------------------------------------------------------------
# Скалярний добуток
Abs := a -> simplify(Norm(a, 2, conjugate = false)^2, trig):

# Кватерніонне множення
QuaternionMultiply := proc(q1, q2)
    return simplify(<
        q1[1]*q2[1] - q1[2]*q2[2] - q1[3]*q2[3] - q1[4]*q2[4],
        q1[1]*q2[2] + q1[2]*q2[1] + q1[3]*q2[4] - q1[4]*q2[3],
        q1[1]*q2[3] - q1[2]*q2[4] + q1[3]*q2[1] + q1[4]*q2[2],
        q1[1]*q2[4] + q1[2]*q2[3] - q1[3]*q2[2] + q1[4]*q2[1]
    >);
end proc:

# Обернений кватерніон
QuaternionInverse := proc(q)
    return [
        q[1]/(q[1]^2 + q[2]^2 + q[3]^2 + q[4]^2),
        -q[2]/(q[1]^2 + q[2]^2 + q[3]^2 + q[4]^2),
        -q[3]/(q[1]^2 + q[2]^2 + q[3]^2 + q[4]^2),
        -q[4]/(q[1]^2 + q[2]^2 + q[3]^2 + q[4]^2)
    ];
end proc:

# Стереографічна проекція S^4(R) -> R^4
StereoProj := proc(X::Vector, R::anything := 1)
    local denom, i, Y;
    denom := R - X[5];
    if denom = 0 then
        error "Стереографічна проекція невизначена в проекційному полюсі";
    end if;
    Y := Vector(4);
    for i from 1 to 4 do
        Y[i] := X[i]/denom;
    end do;
    return Y;
end proc:

# Обернена стереографічна проекція R^4 -> S^4(R)
InvStereoProj := proc(Y::Vector, R::anything := 1)
    local S_sq, denom, i, X;
    S_sq := 0;
    for i from 1 to 4 do
        S_sq := S_sq + Y[i]^2;
    end do;
    denom := S_sq + 1;
    X := Vector(5);
    for i from 1 to 4 do
        X[i] := Y[i]*(2*R)/denom;
    end do;
    X[5] := R*(S_sq - 1)/denom;
    return X;
end proc:

# Якобіан
JacobianMatrix := proc(X, vars)
    local m, n;
    m := Dimension(X);
    n := Dimension(vars);
    return Matrix(m, n, (i, j) -> diff(X[i], vars[j]));
end proc:

# Диференціал відображення
Differential := proc(F, vars)
    return Matrix(Dimension(F), Dimension(vars), (i, j) -> diff(F[i], vars[j]));
end proc:

# Обрізання матриці до квадратної
TrimToSquare := proc(M::Matrix)
    local r, c, k;
    r := RowDimension(M);
    c := ColumnDimension(M);
    k := min(r, c);
    return M[1..k, 1..k];
end proc:

# Обчислення метрики
MetricMatrix := proc(J::Matrix)
    return simplify(Transpose(J) . J);
end proc:

# ------------------------------------------------------------------------------
# Сфери
# ------------------------------------------------------------------------------
# 3-сфера
S3 := (alpha, beta, gamma) -> <
    cos(alpha)*cos(beta),
    cos(alpha)*sin(beta),
    sin(alpha)*cos(gamma),
    sin(alpha)*sin(gamma)
>:

# 4-сфера з 3-сфери за тригонометричними властивостями
S4_global_in_spher := convert(<cos(phi[0])*S3(phi[1], phi[2], phi[3]), sin(phi[0])>, Vector):
Abs(S4_global_in_spher):
S4_stereo := StereoProj(S4_global_in_spher):
X := Vector(4, [x[1], x[2], x[3], x[4]]):
S4_global_in_stereo := InvStereoProj(X)/2:

# 7-сфера
S7 := <cos(psi[0])*S3(psi[1], psi[2], psi[3]), sin(psi[0])*S3(psi[4], psi[5], psi[6])>:
S7 := convert(S7, Vector):
vars := Vector(7, [seq(psi[i], i = 0..6)]):
Jacobian7 := simplify(JacobianMatrix(S7, vars)):
g_S7 := MetricMatrix(Jacobian7):
g_inv_S7 := MatrixInverse(g_S7):

# 4-сфера (база радіуса 1/2)
vars4 := X:
Jacobian4 := simplify(JacobianMatrix(S4_global_in_stereo, vars4)):
g_S4 := MetricMatrix(Jacobian4):

# ------------------------------------------------------------------------------
# Побудова відображення та перевірка субмерсії
# ------------------------------------------------------------------------------
FS7 := simplify(QuaternionMultiply(S7[1..4], QuaternionInverse(S7[5..8]))):
DifferentialFS7 := simplify(Differential(FS7, vars)):
MinorFS7 := TrimToSquare(DifferentialFS7):

# ------------------------------------------------------------------------------
# Побудова ко-базисних векторів (горизонтальний базис A)
# ------------------------------------------------------------------------------
g_S4_sub := simplify(eval(g_S4, [x[1] = FS7[1], x[2] = FS7[2], x[3] = FS7[3], x[4] = FS7[4]]), trig):
CoDiff := Transpose(DifferentialFS7):
Vecs := simplify(g_inv_S7 . CoDiff . g_S4_sub, trig):

# У базовій карті квадрат норми координатного вектора бази є sin(psi[0])^4.
A := [seq(simplify(Vecs[1..7, i]/sin(psi[0])^2, trig), i = 1..4)]:

# ------------------------------------------------------------------------------
# Ядро (вертикальний простір через матрицю переходу J_tau)
# ------------------------------------------------------------------------------
A_mat := MinorFS7:
B_mat := DifferentialFS7[1..4, 5..7]:
# Стовпці A_mat ортогональні: psi[0] визначає радіус cot(psi[0]),
# а psi[1..3] задають одиничний напрям. Тому A^(-1) = (A^T A)^(-1) A^T.
A_gram_inv := DiagonalMatrix([
    sin(psi[0])^4, tan(psi[0])^2,
    tan(psi[0])^2/cos(psi[1])^2,
    tan(psi[0])^2/sin(psi[1])^2
]):
A_inv := simplify(A_gram_inv . Transpose(A_mat), trig):
VertTransform := simplify(Matrix([[-A_inv . B_mat], [IdentityMatrix(3)]]), trig):
V_sph_basis := [seq(VertTransform[1..7, i], i = 1..3)]:

# Додатні норми вертикальних векторів на карті 0 < psi[4] < Pi/2.
V_onb := [
    V_sph_basis[1],
    simplify(V_sph_basis[2]/cos(psi[4]), trig),
    simplify(V_sph_basis[3]/sin(psi[4]), trig)
]:

# ------------------------------------------------------------------------------
# Збірка адаптованого репера E та матриця локальної деформації C
# ------------------------------------------------------------------------------
E := [op(A), op(V_onb)]:
E_mat := Matrix(7, 7, (row, col) -> E[col][row]):

assume(d1 > 0, d2 > 0, d3 > 0):
C1 := Matrix(3, 4, (i, j) -> b[i, j]):
C3 := Matrix([
    [d1, 0, 0],
    [l[2, 1], d2, 0],
    [l[3, 1], l[3, 2], d3]
]):
C := Matrix([
    [IdentityMatrix(4), Matrix(4, 3)],
    [C1, C3]
]):

# Глобальне склеювання через вертикальний проєктор доведено в розділі 3.
# Нижче обчислення проводимо на одній регулярній карті.

AssertZero := proc(value, check_name::string)
    local residual;
    residual := simplify(value, trig);
    if not evalb(residual = 0) then
        error "check %1 failed or did not simplify to zero: %2", check_name, residual;
    end if;
end proc:

CheckFrame := proc()
    local M, i, j, k;
    M := Transpose(E_mat) . g_S7 . E_mat - IdentityMatrix(7);
    for i from 1 to 7 do
        for j from 1 to 7 do
            AssertZero(M[i, j], "original frame Gram matrix");
        end do;
    end do;
    M := DifferentialFS7 . Vecs - IdentityMatrix(4);
    for i from 1 to 4 do
        for j from 1 to 4 do
            AssertZero(M[i, j], "dF composed with its adjoint");
        end do;
    end do;
    M := DifferentialFS7 . E_mat . (C - IdentityMatrix(7));
    for i from 1 to 4 do
        for j from 5 to 7 do
            AssertZero(add(DifferentialFS7[i, k]*E_mat[k, j], k = 1..7), "vertical kernel");
        end do;
        for j from 1 to 7 do
            AssertZero(M[i, j], "dF is unchanged by deformation");
        end do;
    end do;
    printf("PASS: quaternionic Hopf frame and submersion\n");
end proc:
CheckFrame():

# ------------------------------------------------------------------------------
# Структурні функції недеформованого базису E (рахуються один раз)
# ------------------------------------------------------------------------------
E_inv := Transpose(E_mat) . g_S7:

LieBracket := proc(V::Vector, W::Vector, vars_vec::Vector)
    local n, k, m;
    n := Dimension(vars_vec);
    return Vector(n, k -> add(V[m]*diff(W[k], vars_vec[m]) - W[m]*diff(V[k], vars_vec[m]), m = 1..n));
end proc:

for p from 1 to 7 do
    for q from 1 to 7 do
        for r from 1 to 7 do
            lambda[p, q, r] := 0:
        end do:
    end do:
end do:
for p from 1 to 7 do
    for q from p + 1 to 7 do
        br_pq := simplify(E_inv . LieBracket(E[p], E[q], vars), trig):
        for r from 1 to 7 do
            lambda[p, q, r] := br_pq[r]:
            lambda[q, p, r] := -br_pq[r]:
        end do:
    end do:
end do:

# ------------------------------------------------------------------------------
# Оптимізований аналіз кривин для S^7 (підстановка до обчислення дужок Лі)
# ------------------------------------------------------------------------------
ComputeAndAnalyze := proc(C_mat::Matrix)
    local C1_g, C3_g, D1, D2, D3, L21, L31, L32, C3_inv, C_inv,
          E_new_mat, X_b, U_b, BracketNew, FastDirDeriv,
          Br_XU, Br_XX, Br_UU, T_comp, c_coef, K_H, K_M, K_V, K_hat,
           gamma_V, Gamma_V,
           i, j, l, s, a, b, c,
          normA_sq, normT_sq, term1, term2, term3,
          T_norm_sq, KH_mat, KM_mat, KV_mat, RicH_vec, RicV_vec, K_base;

    # 1. Швидка похідна за напрямком
    FastDirDeriv := proc(V::Vector, f)
        local m;
        if f = 0 or not depends(f, {seq(psi[m], m = 0..6)}) then
            return 0;
        end if;
        return add(V[m]*diff(f, vars[m]), m = 1..7);
    end proc;

    # 2. Явна обернена до конкретної матриці C_mat
    C1_g := C_mat[5..7, 1..4];
    C3_g := C_mat[5..7, 5..7];
    D1 := C3_g[1, 1]; D2 := C3_g[2, 2]; D3 := C3_g[3, 3];
    L21 := C3_g[2, 1]; L31 := C3_g[3, 1]; L32 := C3_g[3, 2];
    C3_inv := simplify(Matrix([
        [1/D1, 0, 0],
        [-L21/(D1*D2), 1/D2, 0],
        [(L21*L32 - D2*L31)/(D1*D2*D3), -L32/(D2*D3), 1/D3]
    ]), trig);
    C_inv := simplify(Matrix([
        [IdentityMatrix(4), Matrix(4, 3)],
        [-C3_inv . C1_g, C3_inv]
    ]), trig);

    E_new_mat := E_mat . C_mat;
    X_b := [seq(E_new_mat[1..7, i], i = 1..4)];
    U_b := [seq(E_new_mat[1..7, 4 + j], j = 1..3)];

    # 3. Швидка дужка Лі [E_new[idx1], E_new[idx2]] у новому базисі
    BracketNew := proc(idx1::integer, idx2::integer)
        local Ea, Eb, comp_E, rr, pp, qq;
        Ea := E_new_mat[1..7, idx1];
        Eb := E_new_mat[1..7, idx2];
        comp_E := Vector(7, rr ->
            FastDirDeriv(Ea, C_mat[rr, idx2])
            - FastDirDeriv(Eb, C_mat[rr, idx1])
            + add(add(
                `if`(C_mat[pp, idx1] = 0 or C_mat[qq, idx2] = 0 or lambda[pp, qq, rr] = 0,
                    0, C_mat[pp, idx1]*C_mat[qq, idx2]*lambda[pp, qq, rr]),
                qq = 1..7), pp = 1..7)
        );
        return map(x -> simplify(x, trig), C_inv . comp_E);
    end proc;

    # 4. Тензор T
    for i from 1 to 4 do
        for j from 1 to 3 do
            Br_XU[i, j] := BracketNew(i, 4 + j);
        end do;
    end do;
    for j from 1 to 3 do
        for l from 1 to 3 do
            for i from 1 to 4 do
                T_comp[j, l, i] := simplify((1/2)*(Br_XU[i, j][4 + l] + Br_XU[i, l][4 + j]), trig);
            end do;
        end do;
    end do;
    T_norm_sq := simplify(add(add(add(T_comp[j, l, i]^2, i = 1..4), l = 1..3), j = 1..3), trig);

    # 5. Горизонтальні кривини K_H
    K_base := 4;
    for i from 1 to 4 do
        K_H[i, i] := 0;
        for s from i + 1 to 4 do
            Br_XX[i, s] := BracketNew(i, s);
            for j from 1 to 3 do
                c_coef[i, s, j] := Br_XX[i, s][4 + j];
                c_coef[s, i, j] := -c_coef[i, s, j];
            end do;
            K_H[i, s] := simplify(K_base - (3/4)*add(c_coef[i, s, j]^2, j = 1..3), trig);
            K_H[s, i] := K_H[i, s];
        end do;
    end do;

    # 6. Змішані кривини K_M
    for i from 1 to 4 do
        for j from 1 to 3 do
            normA_sq := (1/4)*add(`if`(s <> i, c_coef[i, s, j]^2, 0), s = 1..4);
            if T_norm_sq = 0 then
                K_M[i, j] := simplify(normA_sq, trig);
            else
                normT_sq := add(T_comp[j, l, i]^2, l = 1..3);
                term1 := FastDirDeriv(X_b[i], T_comp[j, j, i]);
                term2 := add(`if`(s <> i,
                    T_comp[j, j, s]*(`if`(s < i, Br_XX[s, i][i], -Br_XX[i, s][i])),
                    0), s = 1..4);
                term3 := add(T_comp[j, l, i]*(Br_XU[i, j][4 + l] - Br_XU[i, l][4 + j]), l = 1..3);
                K_M[i, j] := simplify(normA_sq - normT_sq + term1 - term2 - term3, trig);
            end if;
        end do;
    end do;

    # 7. Вертикальні кривини K_V
    for a from 1 to 3 do
        for b from 1 to 3 do
            for c from 1 to 3 do
                gamma_V[a, b, c] := 0;
            end do;
        end do;
    end do;
    for a from 1 to 3 do
        for b from a + 1 to 3 do
            Br_UU[a, b] := BracketNew(4 + a, 4 + b);
            for c from 1 to 3 do
                gamma_V[a, b, c] := Br_UU[a, b][4 + c];
                gamma_V[b, a, c] := -gamma_V[a, b, c];
            end do;
        end do;
    end do;
    for a from 1 to 3 do
        for b from 1 to 3 do
            for c from 1 to 3 do
                Gamma_V[a, b, c] := simplify((1/2)*(gamma_V[a, b, c] - gamma_V[b, c, a] + gamma_V[c, a, b]), trig);
            end do;
        end do;
    end do;
    for j from 1 to 3 do
        K_V[j, j] := 0;
        for l from j + 1 to 3 do
            K_hat[j, l] := FastDirDeriv(U_b[j], Gamma_V[l, l, j])
                - FastDirDeriv(U_b[l], Gamma_V[j, l, j])
                + add(Gamma_V[l, l, c]*Gamma_V[j, c, j]
                    - Gamma_V[j, l, c]*Gamma_V[l, c, j]
                    - gamma_V[j, l, c]*Gamma_V[c, l, j], c = 1..3);
            K_V[j, l] := simplify(K_hat[j, l]
                + add(T_comp[j, l, i]^2, i = 1..4)
                - add(T_comp[j, j, i]*T_comp[l, l, i], i = 1..4), trig);
            K_V[l, j] := K_V[j, l];
        end do;
    end do;

    # 8. Кривини Річчі та вивід
    KH_mat := Matrix(4, 4, (i, s) -> K_H[i, s]);
    KM_mat := Matrix(4, 3, (i, j) -> K_M[i, j]);
    KV_mat := Matrix(3, 3, (j, l) -> K_V[j, l]);
    RicH_vec := Vector(4, i -> simplify(add(K_H[i, s], s = 1..4) + add(K_M[i, j], j = 1..3), trig));
    RicV_vec := Vector(3, j -> simplify(add(K_V[j, l], l = 1..3) + add(K_M[i, j], i = 1..4), trig));

    print("========================================================");
    if T_norm_sq = 0 then
        print("1. ГЕОДЕЗИЧНІСТЬ ШАРІВ: T = 0 (шари цілком геодезичні)");
    else
        print("1. КВАДРАТ НОРМИ ДРУГОЇ ФУНДАМЕНТАЛЬНОЇ ФОРМИ:", T_norm_sq);
    end if;
    print("2. ГОРИЗОНТАЛЬНІ K_H:", KH_mat);
    print("3. ЗМІШАНІ K_M:", KM_mat);
    print("4. ВЕРТИКАЛЬНІ K_V:", KV_mat);
    print("5. РІЧЧІ (Ric_H, Ric_V):", RicH_vec, RicV_vec);
    print("========================================================");

    return table([T2 = T_norm_sq, KH = KH_mat, KM = KM_mat, KV = KV_mat, RicH = RicH_vec, RicV = RicV_vec]);
end proc:

# ------------------------------------------------------------------------------
# ТЕСТИ ДЛЯ S^7
# ------------------------------------------------------------------------------
CheckUniformCurvatures := proc(result::table, kh, km, kv, ric_h, ric_v)
    local i, s, j, l;
    AssertZero(result[T2], "uniform T^2");
    for i from 1 to 4 do
        for s from i + 1 to 4 do
            AssertZero(result[KH][i, s] - kh, "uniform K_H");
        end do;
        for j from 1 to 3 do
            AssertZero(result[KM][i, j] - km, "uniform K_M");
        end do;
        AssertZero(result[RicH][i] - ric_h, "uniform horizontal Ricci");
    end do;
    for j from 1 to 3 do
        for l from j + 1 to 3 do
            AssertZero(result[KV][j, l] - kv, "uniform K_V");
        end do;
        AssertZero(result[RicV][j] - ric_v, "uniform vertical Ricci");
    end do;
end proc:

# ТЕСТ 1: Стандартна 7-сфера (C = I_7)
res1 := ComputeAndAnalyze(IdentityMatrix(7)):
CheckUniformCurvatures(res1, 1, 1, 1, 6, 6):
printf("PASS: round S^7\n"):

# ТЕСТ 2: Сфера Берже (рівномірне масштабування шару на параметр t > 0)
assume(t > 0):
C_berger := DiagonalMatrix([1, 1, 1, 1, t, t, t]):
res2 := ComputeAndAnalyze(C_berger):
CheckUniformCurvatures(res2, 4 - 3/t^2, 1/t^2, t^2, 12 - 6/t^2, 2*t^2 + 4/t^2):
printf("PASS: Berger S^7\n"):

# ТЕСТ 3: Додатний масштаб f, залежний від координати бази psi[0].
C_func := DiagonalMatrix([1, 1, 1, 1, f(psi[0]), f(psi[0]), f(psi[0])]):
res3 := ComputeAndAnalyze(C_func):
flog_deriv := diff(f(psi[0]), psi[0])/f(psi[0]):
AssertZero(res3[T2] - 3*flog_deriv^2, "base-dependent scale T^2"):
for i from 1 to 4 do
    for s from i + 1 to 4 do
        AssertZero(res3[KH][i, s] - (4 - 3/f(psi[0])^2), "base-dependent scale K_H"):
    end do:
end do:
for j from 1 to 3 do
    for l_index from j + 1 to 3 do
        AssertZero(res3[KV][j, l_index] - (f(psi[0])^2 - flog_deriv^2), "base-dependent scale K_V"):
    end do:
end do:
printf("PASS: base-dependent scale on S^7\n"):

# ТЕСТ 4: Діагональ C3 — одиниці, піддіагональні елементи C3 константи, C1 = 0
C3_lower := Matrix([
    [1, 0, 0],
    [l21, 1, 0],
    [l31, l32, 1]
]):
C_test4 := Matrix([
    [IdentityMatrix(4), Matrix(4, 3)],
    [Matrix(3, 4), C3_lower]
]):
res4 := ComputeAndAnalyze(C_test4):
# Контрольний приклад ненульової деформації у внутрішній точці карти.
offdiag_sample := evalf(eval(res4[T2], [
    l21 = 1, l31 = 0, l32 = 0,
    psi[0] = Pi/4, psi[1] = Pi/4, psi[2] = Pi/3, psi[3] = Pi/6,
    psi[4] = Pi/4, psi[5] = Pi, psi[6] = Pi
])):
if not type(offdiag_sample, realcons) or not evalb(offdiag_sample > 0) then
    error "off-diagonal sample should have positive T^2: %1", offdiag_sample;
end if:
printf("PASS: off-diagonal sample T^2 = %a\n", offdiag_sample):

# ТЕСТ 5: Діагональ C3 — одиниці (C3 = I_3), лівий нижній блок C1 (3x4) — константи
unassign('b'):
C1_const := Matrix(3, 4, (i, j) -> b[i, j]):
C_test5 := Matrix([
    [IdentityMatrix(4), Matrix(4, 3)],
    [C1_const, IdentityMatrix(3)]
]):
res5 := ComputeAndAnalyze(C_test5):
row1_sq := add(b[1, i]^2, i = 1..4):
row2_sq := add(b[2, i]^2, i = 1..4):
row3_sq := add(b[3, i]^2, i = 1..4):
AssertZero(res5[T2] - (row1_sq + row3_sq/2)*cot(psi[4])^2
    - (row1_sq + row2_sq/2)*tan(psi[4])^2, "constant shifts T^2"):
AssertZero(res5[KV][1, 2] - 1 - row2_sq*tan(psi[4])^2/4, "constant shifts K_V(1,2)"):
AssertZero(res5[KV][1, 3] - 1 - row3_sq*cot(psi[4])^2/4, "constant shifts K_V(1,3)"):
AssertZero(res5[KV][2, 3] - 1 - row1_sq, "constant shifts K_V(2,3)"):
printf("PASS: constant shifts on S^7\n"):
