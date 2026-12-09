# ==============================================================================
# Комплексне відображення Гопфа (S^3 -> S^2_{1/2}), локальні обчислення
# ==============================================================================
restart:
with(LinearAlgebra):

# ------------------------------------------------------------------------------
# Додаткові функції
# ------------------------------------------------------------------------------
# Скалярний добуток (квадрат норми)
Abs := a -> simplify(Norm(a, 2, conjugate = false)^2, trig):

# Комплексне множення (аналог QuaternionMultiply)
ComplexMultiply := proc(z1, z2)
    return simplify(<
        z1[1]*z2[1] - z1[2]*z2[2],
        z1[1]*z2[2] + z1[2]*z2[1]
    >);
end proc:

# Обернений комплексний елемент (аналог QuaternionInverse)
ComplexInverse := proc(z)
    return [
        z[1]/(z[1]^2 + z[2]^2),
        -z[2]/(z[1]^2 + z[2]^2)
    ];
end proc:

# Стереографічна проекція S^2(R) -> R^2
StereoProj2 := proc(X::Vector, R::anything := 1)
    local denom, i, Y;
    denom := R - X[3];
    if denom = 0 then
        error "Стереографічна проекція невизначена в проекційному полюсі";
    end if;
    Y := Vector(2);
    for i from 1 to 2 do
        Y[i] := X[i]/denom;
    end do;
    return Y;
end proc:

# Обернена стереографічна проекція R^2 -> S^2(R)
InvStereoProj2 := proc(Y::Vector, R::anything := 1)
    local S_sq, denom, i, X;
    S_sq := 0;
    for i from 1 to 2 do
        S_sq := S_sq + Y[i]^2;
    end do;
    denom := S_sq + 1;
    X := Vector(3);
    for i from 1 to 2 do
        X[i] := Y[i]*(2*R)/denom;
    end do;
    X[3] := R*(S_sq - 1)/denom;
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
# 1-сфера (коло S^1)
S1 := theta -> <cos(theta), sin(theta)>:

# 2-сфера з 1-сфери за тригонометричними властивостями
S2_global_in_spher := convert(<cos(phi[0])*S1(phi[1]), sin(phi[0])>, Vector):
Abs(S2_global_in_spher):
S2_stereo := StereoProj2(S2_global_in_spher):
X := Vector(2, [x[1], x[2]]):
S2_global_in_stereo := InvStereoProj2(X)/2:

# 3-сфера (карта U_1: alpha[1] in (0, Pi/2), alpha[2], alpha[3] in (0, 2*Pi))
S3 := <cos(alpha[1])*S1(alpha[2]), sin(alpha[1])*S1(alpha[3])>:
S3 := convert(S3, Vector):
vars := Vector(3, [seq(alpha[i], i = 1..3)]):
Jacobian3 := simplify(JacobianMatrix(S3, vars)):
g_S3 := MetricMatrix(Jacobian3):
g_inv_S3 := MatrixInverse(g_S3):

# 2-сфера (база радіуса 1/2)
vars2 := X:
Jacobian2 := simplify(JacobianMatrix(S2_global_in_stereo, vars2)):
g_S2 := MetricMatrix(Jacobian2):

# ------------------------------------------------------------------------------
# Побудова відображення Гопфа та перевірка субмерсії
# ------------------------------------------------------------------------------
FS3 := simplify(ComplexMultiply(S3[1..2], ComplexInverse(S3[3..4]))):
DifferentialFS3 := simplify(Differential(FS3, vars)):
MinorFS3 := TrimToSquare(DifferentialFS3):
det_MinorFS3 := simplify(Determinant(MinorFS3)):

# ------------------------------------------------------------------------------
# Побудова горизонтального ортонормованого базису (підняття з S^2)
# ------------------------------------------------------------------------------
g_S2_sub := simplify(eval(g_S2, [x[1] = FS3[1], x[2] = FS3[2]]), trig):
CoDiff := Transpose(DifferentialFS3):
Vecs := simplify(g_inv_S3 . CoDiff . g_S2_sub, trig):

# У базовій карті квадрат норми координатного вектора бази є sin(alpha[1])^4.
A := [
    simplify(Vecs[1..3, 1]/sin(alpha[1])^2, trig),
    simplify(Vecs[1..3, 2]/sin(alpha[1])^2, trig)
]:

# ------------------------------------------------------------------------------
# Ядро (вертикальний простір через матрицю переходу J_tau)
# ------------------------------------------------------------------------------
A_mat := MinorFS3:
B_mat := DifferentialFS3[1..2, 3..3]:
VertTransform := simplify(Matrix([[-MatrixInverse(A_mat) . B_mat], [IdentityMatrix(1)]]), trig):
V_sph_basis := [VertTransform[1..3, 1]]:
# Дотичний вектор до одиничного кола шару вже має норму 1.
V_onb := V_sph_basis:

# ------------------------------------------------------------------------------
# Збірка адаптованого репера E та матриця локальної деформації C
# ------------------------------------------------------------------------------
E := [op(A), op(V_onb)]:
E_mat := Matrix(3, 3, (row, col) -> E[col][row]):

assume(d1 > 0):
C1 := Matrix(1, 2, (i, j) -> b[i, j]):
C3 := Matrix([[d1]]):
C := Matrix([
    [IdentityMatrix(2), Matrix(2, 1)],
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
    local M, i, j;
    AssertZero(det_MinorFS3 + cos(alpha[1])/sin(alpha[1])^3, "Jacobian minor");
    M := Transpose(E_mat) . g_S3 . E_mat - IdentityMatrix(3);
    for i from 1 to 3 do
        for j from 1 to 3 do
            AssertZero(M[i, j], "original frame Gram matrix");
        end do;
    end do;
    M := DifferentialFS3 . Vecs - IdentityMatrix(2);
    for i from 1 to 2 do
        for j from 1 to 2 do
            AssertZero(M[i, j], "dF composed with its adjoint");
        end do;
    end do;
    M := DifferentialFS3 . E_mat . (C - IdentityMatrix(3));
    for i from 1 to 2 do
        AssertZero(add(DifferentialFS3[i, j]*E_mat[j, 3], j = 1..3), "vertical kernel");
        for j from 1 to 3 do
            AssertZero(M[i, j], "dF is unchanged by deformation");
        end do;
    end do;
    printf("PASS: complex Hopf frame and submersion\n");
end proc:
CheckFrame():

# ------------------------------------------------------------------------------
# Структурні функції недеформованого базису E (обчислюються один раз)
# ------------------------------------------------------------------------------
E_inv := Transpose(E_mat) . g_S3:
LieBracket := proc(V::Vector, W::Vector, vars_vec::Vector)
    local n, k, m;
    n := Dimension(vars_vec);
    return Vector(n, k -> add(V[m]*diff(W[k], vars_vec[m]) - W[m]*diff(V[k], vars_vec[m]), m = 1..n));
end proc:

for p from 1 to 3 do
    for q from 1 to 3 do
        for r from 1 to 3 do
            lambda[p, q, r] := 0:
        end do:
    end do:
end do:
for p from 1 to 3 do
    for q from p + 1 to 3 do
        br_pq := simplify(E_inv . LieBracket(E[p], E[q], vars), trig):
        for r from 1 to 3 do
            lambda[p, q, r] := br_pq[r]:
            lambda[q, p, r] := -br_pq[r]:
        end do:
    end do:
end do:

# ------------------------------------------------------------------------------
# Оптимізований аналіз кривин для S^3 (підстановка до обчислення дужок Лі)
# ------------------------------------------------------------------------------
ComputeAndAnalyze := proc(C_mat::Matrix)
    local C1_g, D1, C3_inv, C_inv, E_new_mat, X_b,
          BracketNew, FastDirDeriv, Br_XU, Br_XX,
          T_comp, c_coef, K_H, K_M,
          i, s, normA_sq, normT_sq, term1, term2,
          T_norm_sq, KH_mat, KM_vec, RicH_vec, RicV_vec, K_base;

    # 1. Швидка похідна за напрямком
    FastDirDeriv := proc(V::Vector, f)
        local m;
        if f = 0 or not depends(f, {seq(alpha[m], m = 1..3)}) then
            return 0;
        end if;
        return add(V[m]*diff(f, vars[m]), m = 1..3);
    end proc;

    # 2. Явна обернена до матриці C_mat (3x3)
    C1_g := C_mat[3..3, 1..2];
    D1 := C_mat[3, 3];
    C3_inv := Matrix([[1/D1]]);
    C_inv := simplify(Matrix([
        [IdentityMatrix(2), Matrix(2, 1)],
        [-C3_inv . C1_g, C3_inv]
    ]), trig);

    E_new_mat := E_mat . C_mat;
    X_b := [seq(E_new_mat[1..3, i], i = 1..2)];

    # 3. Швидка дужка Лі [E_new[idx1], E_new[idx2]] у новому базисі
    BracketNew := proc(idx1::integer, idx2::integer)
        local Ea, Eb, comp_E, rr, pp, qq;
        Ea := E_new_mat[1..3, idx1];
        Eb := E_new_mat[1..3, idx2];
        comp_E := Vector(3, rr ->
            FastDirDeriv(Ea, C_mat[rr, idx2])
            - FastDirDeriv(Eb, C_mat[rr, idx1])
            + add(add(
                `if`(C_mat[pp, idx1] = 0 or C_mat[qq, idx2] = 0 or lambda[pp, qq, rr] = 0,
                    0, C_mat[pp, idx1]*C_mat[qq, idx2]*lambda[pp, qq, rr]),
                qq = 1..3), pp = 1..3)
        );
        return map(x -> simplify(x, trig), C_inv . comp_E);
    end proc;

    # 4. Тензор О'Ніла T (dim V = 1 => j = l = 1)
    for i from 1 to 2 do
        Br_XU[i, 1] := BracketNew(i, 3);
        T_comp[1, 1, i] := simplify(Br_XU[i, 1][3], trig);
    end do;
    T_norm_sq := simplify(add(T_comp[1, 1, i]^2, i = 1..2), trig);

    # 5. Горизонтальні кривини K_H (база S^2 радіуса 1/2 має K_base = 4)
    K_base := 4;
    K_H[1, 1] := 0;
    K_H[2, 2] := 0;
    Br_XX[1, 2] := BracketNew(1, 2);
    c_coef[1, 2, 1] := Br_XX[1, 2][3];
    c_coef[2, 1, 1] := -c_coef[1, 2, 1];
    K_H[1, 2] := simplify(K_base - (3/4)*c_coef[1, 2, 1]^2, trig);
    K_H[2, 1] := K_H[1, 2];

    # 6. Змішані кривини K_M (при dim V = 1 член g(D_{X_i} U_1, U_1) = 0 тотожно)
    for i from 1 to 2 do
        normA_sq := (1/4)*c_coef[1, 2, 1]^2;
        if T_norm_sq = 0 then
            K_M[i, 1] := simplify(normA_sq, trig);
        else
            normT_sq := T_comp[1, 1, i]^2;
            term1 := FastDirDeriv(X_b[i], T_comp[1, 1, i]);
            term2 := add(`if`(s <> i,
                T_comp[1, 1, s]*(`if`(s < i, Br_XX[s, i][i], -Br_XX[i, s][i])),
                0), s = 1..2);
            K_M[i, 1] := simplify(normA_sq - normT_sq + term1 - term2, trig);
        end if;
    end do;

    # 7. Кривини Річчі та вивід (вертикальних 2-площин при dim V = 1 немає)
    KH_mat := Matrix(2, 2, (i, s) -> K_H[i, s]);
    KM_vec := Matrix(2, 1, (i, j) -> K_M[i, 1]);
    RicH_vec := Vector(2, i -> simplify(add(K_H[i, s], s = 1..2) + K_M[i, 1], trig));
    RicV_vec := Vector(1, [simplify(add(K_M[i, 1], i = 1..2), trig)]);

    print("========================================================");
    if T_norm_sq = 0 then
        print("1. ГЕОДЕЗИЧНІСТЬ ШАРІВ: T = 0 (шари S^1 цілком геодезичні)");
    else
        print("1. КВАДРАТ НОРМИ ДРУГОЇ ФУНДАМЕНТАЛЬНОЇ ФОРМИ:", T_norm_sq);
    end if;
    print("2. ГОРИЗОНТАЛЬНА КРИВИНА K_H:", KH_mat);
    print("3. ЗМІШАНІ КРИВИНИ K_M:", KM_vec);
    print("4. ВЕРТИКАЛЬНІ КРИВИНИ K_V: не визначені (dim V = 1)");
    print("5. РІЧЧІ (Ric_H, Ric_V):", RicH_vec, RicV_vec);
    print("========================================================");

    return table([T2 = T_norm_sq, KH = KH_mat, KM = KM_vec, RicH = RicH_vec, RicV = RicV_vec]);
end proc:

# ------------------------------------------------------------------------------
# ТЕСТИ ДЛЯ S^3
# ------------------------------------------------------------------------------
CheckUniformCurvatures := proc(result::table, kh, km, ric_h, ric_v)
    local i;
    AssertZero(result[T2], "uniform T^2");
    AssertZero(result[KH][1, 2] - kh, "uniform K_H");
    for i from 1 to 2 do
        AssertZero(result[KM][i, 1] - km, "uniform K_M");
        AssertZero(result[RicH][i] - ric_h, "uniform horizontal Ricci");
    end do;
    AssertZero(result[RicV][1] - ric_v, "uniform vertical Ricci");
end proc:

unassign('b'):

# ТЕСТ 1: Стандартна 3-сфера (C = I_3)
# Очікуємо: T = 0, K_H = 1, K_M = 1, Ric_H = [2, 2], Ric_V = [2]
res1 := ComputeAndAnalyze(IdentityMatrix(3)):
CheckUniformCurvatures(res1, 1, 1, 2, 2):
printf("PASS: round S^3\n"):

# ТЕСТ 2: 3-сфера Берже (масштабування шару S^1 на параметр t > 0)
assume(t > 0):
C_berger := DiagonalMatrix([1, 1, t]):
res2 := ComputeAndAnalyze(C_berger):
CheckUniformCurvatures(res2, 4 - 3/t^2, 1/t^2, 4 - 2/t^2, 2/t^2):
printf("PASS: Berger S^3\n"):

# ТЕСТ 3: Додатний масштаб f, залежний від координати бази alpha[1].
C_func := DiagonalMatrix([1, 1, f(alpha[1])]):
res3 := ComputeAndAnalyze(C_func):
flog_deriv := diff(f(alpha[1]), alpha[1])/f(alpha[1]):
AssertZero(res3[T2] - flog_deriv^2, "base-dependent scale T^2"):
AssertZero(res3[KH][1, 2] - (4 - 3/f(alpha[1])^2), "base-dependent scale K_H"):
printf("PASS: base-dependent scale on S^3\n"):

# ТЕСТ 4: Сталі горизонтальні зсуви та довільний сталий масштаб t > 0.
C1_const := Matrix([[b[1, 1], b[1, 2]]]):
C_shift := Matrix([
    [IdentityMatrix(2), Matrix(2, 1)],
    [C1_const, Matrix([[t]])]
]):
res4 := ComputeAndAnalyze(C_shift):
AssertZero(res4[T2], "constant shifts T^2"):
AssertZero(res4[KH][1, 2] + 3*res4[KM][1, 1] - 4, "constant shifts K_H + 3 K_M"):
AssertZero(res4[RicV][1] - 2*res4[KM][1, 1], "constant shifts vertical Ricci"):
printf("PASS: constant shifts on S^3\n"):

# ТЕСТ 5: Несталий потенціал phi = sin(s), s = alpha[2], a_0 = 2.
# За конструктивним критерієм b_i/d_1 = -X_i(phi), 1/d_1 = a_0 + V(phi).
potential := sin(alpha[2]):
inv_scale := 2 + simplify(E_mat[2, 3]*diff(potential, alpha[2]), trig):
C_potential := Matrix([
    [IdentityMatrix(2), Matrix(2, 1)],
    [Matrix(1, 2, (i, j) -> -E_mat[2, j]*diff(potential, alpha[2])/inv_scale),
     Matrix([[1/inv_scale]])]
]):
res5 := ComputeAndAnalyze(C_potential):
AssertZero(res5[T2], "nonconstant periodic potential T^2"):
printf("PASS: nonconstant periodic potential on S^3\n"):
