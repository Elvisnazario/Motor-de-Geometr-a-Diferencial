import sympy as sp

def verificacion_geometrica_completa():
    print("=======================================================================")
    print("   MOTOR DE GEOMETRÍA DIFERENCIAL: VERIFICACIÓN SIMBÓLICA DE NAZARIO")
    print("   Cálculo de Invariantes de Riemann, Ricci y Tensor de Einstein")
    print("   Autor: Elvis Omar Nazario Espinoza")
    print("=======================================================================\n")
    
    # 1. DEFINICIÓN DE COORDENADAS Y PARÁMETROS FÍSICOS
    # t=0, r=1, theta=2, phi=3
    r, M, K_0, rho_0 = sp.symbols('r M K_0 rho_0', real=True, positive=True)
    theta = sp.Symbol('theta', real=True)
    
    # Métrica de la Atracción Energética de Nazario (T00 propto r^-4)
    # A(r) = (K0 * r^4 - 2 * M * K0 * r^3 + rho0) / (K0 * r^4 + rho0)
    A = (K_0 * r**4 - 2.0 * M * K_0 * r**3 + rho_0) / (K_0 * r**4 + rho_0)
    
    # Componentes de la métrica g_mu_nu
    # g_00 = -A, g_11 = 1/A, g_22 = r^2, g_33 = r^2 * sin(theta)^2
    g = [
        [-A, 0, 0, 0],
        [0, 1/A, 0, 0],
        [0, 0, r**2, 0],
        [0, 0, 0, r**2 * sp.sin(theta)**2]
    ]
    
    # Métrica inversa g^mu_nu
    g_inv = [
        [-1/A, 0, 0, 0],
        [0, A, 0, 0],
        [0, 0, 1/r**2, 0],
        [0, 0, 0, 1/(r**2 * sp.sin(theta)**2)]
    ]
    
    coords = [sp.Symbol('t', real=True), r, theta, sp.Symbol('phi', real=True)]
    
    # Auxiliares de derivación para simplificar las expresiones
    def diff_g(i, j, k):
        return sp.diff(g[i][j], coords[k])
        
    print("[1/5] Calculando Símbolos de Christoffel (Gamma^lambda_mu_nu)...")
    Gamma = [[[0 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for l in range(4):
        for m in range(4):
            for n in range(4):
                val = 0
                for s in range(4):
                    val += 0.5 * g_inv[l][s] * (diff_g(n, s, m) + diff_g(m, s, n) - diff_g(m, n, s))
                Gamma[l][m][n] = sp.simplify(val)
                
    print("[2/5] Calculando Tensor de Riemann (R^rho_sigma_mu_nu)...")
    Riemann = [[[[0 for _ in range(4)] for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for r_idx in range(4):
        for s_idx in range(4):
            for m_idx in range(4):
                for n_idx in range(4):
                    # R^rho_sigma_mu_nu = d_mu(Gamma^rho_nu_sigma) - d_nu(Gamma^rho_mu_sigma)
                    term1 = sp.diff(Gamma[r_idx][n_idx][s_idx], coords[m_idx])
                    term2 = sp.diff(Gamma[r_idx][m_idx][s_idx], coords[n_idx])
                    # + Gamma^rho_mu_tau * Gamma^tau_nu_sigma
                    term3 = sum(Gamma[r_idx][m_idx][t_idx] * Gamma[t_idx][n_idx][s_idx] for t_idx in range(4))
                    # - Gamma^rho_nu_tau * Gamma^tau_mu_sigma
                    term4 = sum(Gamma[r_idx][n_idx][t_idx] * Gamma[t_idx][m_idx][s_idx] for t_idx in range(4))
                    Riemann[r_idx][s_idx][m_idx][n_idx] = sp.simplify(term1 - term2 + term3 - term4)

    print("[3/5] Calculando Tensor de Ricci (R_mu_nu) y Escalar de Ricci (R)...")
    Ricci_tensor = [[0 for _ in range(4)] for _ in range(4)]
    for m_idx in range(4):
        for n_idx in range(4):
            # R_mu_nu es la contracción R^rho_mu_rho_nu
            Ricci_tensor[m_idx][n_idx] = sp.simplify(sum(Riemann[r_idx][m_idx][r_idx][n_idx] for r_idx in range(4)))
            
    # Escalar de Ricci R = g^mu_nu * R_mu_nu
    Ricci_scalar = sp.simplify(sum(g_inv[i][j] * Ricci_tensor[i][j] for i in range(4) for j in range(4)))
    
    print("[4/5] Calculando Tensor de Einstein (G_mu_nu)...")
    Einstein_tensor = [[0 for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4):
            Einstein_tensor[i][j] = sp.simplify(Ricci_tensor[i][j] - 0.5 * g[i][j] * Ricci_scalar)
            
    print("[5/5] Calculando Escalar de Kretschmann (K) mediante contracción de Riemann...")
    # R_lambda_sigma_mu_nu = g_lambda_rho * R^rho_sigma_mu_nu
    # R^lambda_sigma_mu_nu = g^lambda_a g^sigma_b g^mu_c g^nu_d R_a_b_c_d
    # K = R_lambda_sigma_mu_nu * R^lambda_sigma_mu_nu
    Kretschmann = 0
    for l in range(4):
        for s in range(4):
            for m_idx in range(4):
                for n_idx in range(4):
                    R_cov = sum(g[l][rho] * Riemann[rho][s][m_idx][n_idx] for rho in range(4))
                    R_con = sum(g_inv[l][a] * g_inv[s][b] * g_inv[m_idx][c] * g_inv[n_idx][d] * 
                                sum(g[a][rho] * Riemann[rho][b][c][d] for rho in range(4))
                                for a in range(4) for b in range(4) for c in range(4) for d in range(4))
                    Kretschmann += R_cov * R_con
    Kretschmann = sp.simplify(Kretschmann)
    
    print("\n=======================================================================")
    print("   RESULTADOS DEL ANÁLISIS ASINTÓTICO EN EL ORIGEN (r -> 0)")
    print("=======================================================================")
    
    # Evaluamos los límites asintóticos en r -> 0 usando desarrollo de Taylor
    print("\n--- COMPONENTE TEMPORAL DE LA MÉTRICA A(r) ---")
    A_limit = sp.series(A, r, 0, 5)
    print(f"A(r) cerca del origen:\n{A_limit}")
    
    print("\n--- ESCALAR DE RICCI R ---")
    R_limit = sp.series(Ricci_scalar, r, 0, 3)
    print(f"R(r) cerca del origen:\n{R_limit}")
    
    print("\n--- COMPONENTE DE ENERGÍA EFECTIVA G^t_t (Densidad de Energía rho_efectiva) ---")
    # G^t_t = g^tt * G_tt
    G_tt_con = sp.simplify(g_inv[0][0] * Einstein_tensor[0][0])
    G_tt_limit = sp.series(G_tt_con, r, 0, 3)
    print(f"G^t_t cerca del origen:\n{G_tt_limit}")
    
    print("\n--- ESCALAR DE KRETSCHMANN COMPLETO K ---")
    K_limit = sp.series(Kretschmann, r, 0, 3)
    print(f"K(r) cerca del origen:\n{K_limit}")
    print("=======================================================================")

if __name__ == "__main__":
    verificacion_geometrica_completa()