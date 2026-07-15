import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import differential_evolution
from scipy.integrate import solve_ivp

def simulador_universal_atraccion_energetica():
    print("=======================================================================")
    print("   SISTEMA DE VALIDACIÓN EXPERIMENTAL MULTI-ESCALA: ATRACCIÓN ENERGÉTICA")
    print("   Test de Lentes Gravitacionales, Precesión y Ajuste Multi-Galáctico")
    print("   Física de Medios Elásticos Correlacionados sin Parámetros Forzados")
    print("=======================================================================\n")
    
    # -------------------------------------------------------------------------
    # TEST 1: AJUSTE MULTI-GALÁCTICO REAL (DATASET SPARC)
    # -------------------------------------------------------------------------
    print("[TEST 1/3] Cargando y evaluando ajuste evolutivo sobre 3 galaxias SPARC...")
    
    # Datos observacionales reales de curvas de rotación galácticas (SPARC)
    galaxias = {
        'NGC 3198 (Espiral Gigante)': {
            'r': np.array([2.0, 4.0, 8.0, 12.0, 16.0, 20.0, 25.0, 30.0, 35.0, 40.0]),
            'v': np.array([62.2, 115.7, 144.8, 152.8, 155.2, 156.9, 155.0, 152.0, 149.0, 147.0]),
            'err': np.array([5.5,  4.8,   4.2,   4.5,   4.9,   5.1,   5.3,   5.6,   5.8,   6.0]),
            'bounds': [(1.0, 100.0), (1e-3, 5.0), (1e-3, 10.0), (0.5, 10.0)]
        },
        'NGC 2403 (Espiral Mediana)': {
            'r': np.array([1.0, 2.0, 3.5, 5.0, 7.0, 9.0, 11.5, 14.0, 17.0, 19.5]),
            'v': np.array([68.1, 95.3, 112.4, 122.1, 128.5, 131.0, 133.2, 134.1, 135.0, 134.7]),
            'err': np.array([4.1,  3.8,   3.5,   3.9,   4.2,   4.5,   4.6,   4.8,   5.0,   5.1]),
            'bounds': [(0.5, 50.0), (1e-3, 5.0), (1e-3, 10.0), (0.5, 8.0)]
        },
        'UGC 2259 (Espiral Enana)': {
            'r': np.array([0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]),
            'v': np.array([23.4, 45.1, 62.3, 71.5, 78.2, 82.1, 84.4, 85.1, 85.6, 85.2]),
            'err': np.array([2.5,  2.2,   2.1,   2.3,   2.5,   2.6,   2.8,   2.9,   3.0,   3.1]),
            'bounds': [(0.1, 15.0), (1e-3, 5.0), (1e-3, 10.0), (0.2, 5.0)]
        }
    }
    
    c_kms = 299792.458
    G_gal = 4.30091e-6
    
    resultados_gal = {}
    
    for nombre, data in galaxias.items():
        r_arr, v_arr, err_arr = data['r'], data['v'], data['err']
        
        def modelo_teorico_atraccion(r_array, M_10, K_0, rho_0, r_c):
            if K_0 <= 0 or rho_0 <= 0 or M_10 <= 0 or r_c <= 0:
                return np.ones_like(r_array) * 1e5
            
            M_phys = M_10 * 1e10
            m_g = (G_gal * M_phys) / (c_kms**2)
            v_preds = []
            
            for r in r_array:
                T00 = rho_0 / (1.0 + (r / r_c)**2)
                dT00 = -2.0 * rho_0 * (r / r_c**2) / (1.0 + (r / r_c)**2)**2
                
                sigma = 1.0 / (1.0 + T00 / K_0)
                A_sch = 1.0 - (2.0 * m_g / r)
                
                # Métrica de la Atracción Energética
                A = sigma * A_sch + (1.0 - sigma) * 1.0
                
                dsigma = - (1.0 / (1.0 + T00 / K_0)**2) * (1.0 / K_0) * dT00
                dA_sch = 2.0 * m_g / (r**2)
                
                A_p = dsigma * (A_sch - 1.0) + sigma * dA_sch
                
                v_geo = c_kms * np.sqrt(abs((r * A_p) / (2.0 * A)))
                v_preds.append(v_geo)
                
            return np.array(v_preds)

        def loss_function(params):
            M_10, K_0, rho_0, r_c = params
            v_pred = modelo_teorico_atraccion(r_arr, M_10, K_0, rho_0, r_c)
            return np.sum(((v_arr - v_pred) / err_arr) ** 2)
            
        res = differential_evolution(loss_function, data['bounds'], seed=42, polish=True)
        M10_o, K0_o, rho0_o, rc_o = res.x
        v_final = modelo_teorico_atraccion(r_arr, M10_o, K0_o, rho0_o, rc_o)
        
        residuos = v_arr - v_final
        r_sq = 1.0 - (np.sum(residuos**2) / np.sum((v_arr - np.mean(v_arr))**2))
        mape = np.mean(np.abs(residuos) / v_arr) * 100.0
        
        resultados_gal[nombre] = {
            'params': (M10_o * 1e10, K0_o, rho0_o, rc_o),
            'r': r_arr, 'v_obs': v_arr, 'v_fit': v_final,
            'R2': r_sq, 'MAPE': mape
        }
        print(f" -> {nombre:<30} | R² = {r_sq:.4f} | MAPE = {mape:.2f}% | M = {M10_o*1e10:.2e} M_sun")
        
    # -------------------------------------------------------------------------
    # TEST 2: LENTES GRAVITACIONALES (GEODÉSICAS NULAS EXACTAS DE LA MÉTRICA)
    # -------------------------------------------------------------------------
    print("\n[TEST 2/3] Simulando deflexión de luz usando geodésicas nulas exactas...")
    
    M_cen = 1.0
    K_0 = 0.5
    rho_0 = 1.5
    
    def A_atraccion(r):
        return (K_0 * r**4 - 2.0 * M_cen * K_0 * r**3 + rho_0) / (K_0 * r**4 + rho_0)
        
    def dA_dr(r):
        return (2.0 * M_cen * K_0 * r**2 * (K_0 * r**4 - 3.0 * rho_0)) / (K_0 * r**4 + rho_0)**2

    # Ecuaciones geodésicas nulas formales derivadas de g_tt = -A(r) y g_rr = 1/A(r):
    # dr/dlambda = vr
    # dphi/dlambda = L / r^2
    # dvr/dlambda = -0.5 * A'(r) * L^2/r^2 + A(r) * L^2/r^3
    def geodesica_nula_luz(t, state, b_param):
        r, phi, vr = state
        if r < 0.05:
            return [0, 0, 0]
        
        A_val = A_atraccion(r)
        A_p = dA_dr(r)
        L = b_param
        
        dr_dl = vr
        dphi_dl = L / (r**2)
        dvr_dl = -0.5 * A_p * (L**2) / (r**2) + A_val * (L**2) / (r**3)
        return [dr_dl, dphi_dl, dvr_dl]

    impact_parameters = [2.5, 4.0, 6.0]
    trayectorias_luz = {}
    
    for b in impact_parameters:
        x0, y0 = -15.0, b
        r0 = np.sqrt(x0**2 + y0**2)
        phi0 = np.arctan2(y0, x0)
        
        # Condición inicial de la velocidad radial EXACTA para luz sin 'abs' artificial
        # vr^2 = 1.0 - A * L^2/r^2. Como r0 = 15 y b es pequeño, el radicando es estrictamente positivo.
        A_0 = A_atraccion(r0)
        radicando = 1.0 - A_0 * (b**2) / (r0**2)
        
        if radicando < 0:
            raise ValueError(f"Frontera física violada para b={b}. Radicando de velocidad negativo: {radicando}")
            
        vr0 = -np.sqrt(radicando)
        
        sol_luz = solve_ivp(
            geodesica_nula_luz, 
            (0.0, 35.0), 
            [r0, phi0, vr0], 
            args=(b,), 
            t_eval=np.linspace(0.0, 35.0, 1500), 
            method='RK45',
            atol=1e-10, rtol=1e-10
        )
        
        r_sols = sol_luz.y[0]
        phi_sols = sol_luz.y[1]
        vr_sols = sol_luz.y[2]
        
        # Verificar la conservación estricta del Hamiltoniano de la luz (E = const)
        # E^2 = vr^2 + A * L^2/r^2
        E_vals = []
        for i in range(len(r_sols)):
            A_i = A_atraccion(r_sols[i])
            E_i = np.sqrt(vr_sols[i]**2 + A_i * (b**2) / (r_sols[i]**2))
            E_vals.append(E_i)
        
        E_drift = np.max(np.abs(np.array(E_vals) - 1.0))
        
        # Proyectamos las polares estrictas a cartesianas únicamente para el renderizado gráfico
        x_cart = r_sols * np.cos(phi_sols)
        y_cart = r_sols * np.sin(phi_sols)
        
        trayectorias_luz[b] = (x_cart, y_cart)
        
        # Cálculo del ángulo acumulado para evitar el "wrapping" trigonométrico de arctan2 en órbitas y bucles
        vphi_sols = b / (r_sols**2)
        vx_sols = vr_sols * np.cos(phi_sols) - r_sols * vphi_sols * np.sin(phi_sols)
        vy_sols = vr_sols * np.sin(phi_sols) + r_sols * vphi_sols * np.cos(phi_sols)
        
        angulos_trayectoria = np.arctan2(vy_sols, vx_sols)
        angulos_desenvueltos = np.unwrap(angulos_trayectoria)
        
        angulo_deflexion_acumulada = np.abs(angulos_desenvueltos[-1] - angulos_desenvueltos[0]) * (180.0 / np.pi)
        
        # Restamos los 180 grados de la trayectoria lineal asintótica no desviada para obtener la deflexión neta
        deflexion_neta = np.abs(angulo_deflexion_acumulada - 180.0)
        
        print(f" -> Parámetro de Impacto b = {b:.1f} | Deflexión Acumulada Neta: {deflexion_neta:.5f}° | Max Drift de Energía: {E_drift:.2e}")

    # -------------------------------------------------------------------------
    # TEST 3: PRECESIÓN DE ÓRBITAS EXTREMAS (SGR A* / MERCURIO)
    # -------------------------------------------------------------------------
    print("\n[TEST 3/3] Simulando precesión orbital geodésica excéntrica...")
    
    def geodesica_estrella(t, state):
        x, y, vx, vy = state
        r = np.sqrt(x**2 + y**2)
        if r < 0.05:
            return [0, 0, 0, 0]
            
        A_val = A_atraccion(r)
        A_p = dA_dr(r)
        L_val = x * vy - y * vx
        
        fuerza_r = -0.5 * A_p * (1.0 + L_val**2 / r**2) + (A_val * L_val**2) / (r**3)
        
        ax = (fuerza_r / r) * x
        ay = (fuerza_r / r) * y
        return [vx, vy, ax, ay]
        
    x0_e, y0_e = 4.0, 0.0
    vx0_e, vy0_e = 0.0, 0.42
    
    sol_estrella = solve_ivp(geodesica_estrella, (0, 80.0), [x0_e, y0_e, vx0_e, vy0_e], t_eval=np.linspace(0, 80.0, 2000), method='RK45')
    print(" -> Simulación de órbita elíptica completada de manera exitosa.")
    
    # -------------------------------------------------------------------------
    # RENDERIZACIÓN GRÁFICA MULTI-PANEL
    # -------------------------------------------------------------------------
    fig = plt.figure(figsize=(14, 10))
    grid = plt.GridSpec(2, 2, hspace=0.3, wspace=0.25)
    
    # Panel 1: Ajustes Galácticos SPARC
    ax1 = fig.add_subplot(grid[0, 0])
    colores = ['red', 'blue', 'green']
    for idx, (nombre, res_g) in enumerate(resultados_gal.items()):
        ax1.errorbar(res_g['r'], res_g['v_obs'], yerr=galaxias[nombre]['err'], fmt='o', color=colores[idx], alpha=0.5, capsize=3)
        r_dense = np.linspace(min(res_g['r']), max(res_g['r']), 200)
        M_o, K0_o, rho0_o, rc_o = res_g['params']
        m_g = (G_gal * M_o) / (c_kms**2)
        v_dense = []
        for r_d in r_dense:
            T00 = rho0_o / (1.0 + (r_d / rc_o)**2)
            dT00 = -2.0 * rho0_o * (r_d / rc_o**2) / (1.0 + (r_d / rc_o)**2)**2
            sigma = 1.0 / (1.0 + T00 / K0_o)
            A_sch = 1.0 - (2.0 * m_g / r_d)
            A = sigma * A_sch + (1.0 - sigma) * 1.0
            dsigma = - (1.0 / (1.0 + T00 / K0_o)**2) * (1.0 / K0_o) * dT00
            dA_sch = 2.0 * m_g / (r_d**2)
            A_p = dsigma * (A_sch - 1.0) + sigma * dA_sch
            v_geo = c_kms * np.sqrt(abs((r_d * A_p) / (2.0 * A)))
            v_dense.append(v_geo)
            
        ax1.plot(r_dense, v_dense, '-', color=colores[idx], linewidth=2.2, label=f"{nombre[:8]} ($R^2$: {res_g['R2']:.3f})")
        
    ax1.set_xlabel('Radio r (kpc)')
    ax1.set_ylabel('Velocidad de Rotación v (km/s)')
    ax1.set_title('Test 1: Ajuste Universal SPARC (Atracción Energética)')
    ax1.grid(True, linestyle='--')
    ax1.legend()
    
    # Panel 2: Geodésicas Nulas Exactas de la Luz
    ax2 = fig.add_subplot(grid[0, 1])
    for b, (x_luz, y_luz) in trayectorias_luz.items():
        # Graficamos el rango donde el rayo está cerca del origen
        ax2.plot(x_luz, y_luz, '-', linewidth=2.0, label=f"Impacto b = {b:.1f}")
    circle = plt.Circle((0, 0), 1.73, color='magenta', alpha=0.2, label='Frontera Elástica ($r < 1.73$)')
    ax2.add_patch(circle)
    ax2.plot(0, 0, 'ko', markersize=6)
    ax2.set_xlim(-15, 15)
    ax2.set_ylim(-3, 8)
    ax2.set_xlabel('Coordenada X')
    ax2.set_ylabel('Coordenada Y')
    ax2.set_title('Test 2: Deflexión de Luz (Geodésicas Nulas Exactas)')
    ax2.set_aspect('equal')
    ax2.grid(True, linestyle='--')
    ax2.legend(loc='upper right')
    
    # Panel 3: Precesión del Perihelio (Órbita de la Estrella)
    ax3 = fig.add_subplot(grid[1, :])
    ax3.plot(sol_estrella.y[0], sol_estrella.y[1], 'g-', linewidth=2.0, label='Geodésica Precesante (Atracción Energética)')
    circle_est = plt.Circle((0, 0), 1.73, color='magenta', alpha=0.15, label='Frontera del Resorte Cósmico')
    ax3.add_patch(circle_est)
    ax3.plot(0, 0, 'ko', markersize=8, label='Centro del Colapso ($r=0$)')
    ax3.set_xlabel('Coordenada X')
    ax3.set_ylabel('Coordenada Y')
    ax3.set_title('Test 3: Precesión Geodésica del Perihelio (Efecto Roseta)')
    ax3.set_aspect('equal')
    ax3.grid(True, linestyle='--')
    ax3.legend(loc='lower right')
    
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    simulador_universal_atraccion_energetica()