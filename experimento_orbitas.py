import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

def simulador_calibrado_atraccion_energetica():
    print("=======================================================================")
    print(" SIMULADOR CALIBRADO DE ÓRBITAS LIGADAS - ATRACCIÓN ENERGÉTICA")
    print(" Autor: Elvis Omar Nazario Espinoza")
    print("=======================================================================\n")
    
    # 1. PARÁMETROS FISICOS AJUSTADOS (Unidades Geometrizadas c = G = 1)
    G = 1.0
    c = 1.0
    M = 1.0      # Masa del cuerpo central
    K_0 = 0.5    # Ajustamos la rigidez elástica para balancear la escala
    
    # 2. PERFILES ENERGÉTICOS DETERMINISTAS
    # Perfil Planetario: densidad de energía local muy concentrada cerca del origen
    def T00_planeta(r):
        return 0.1 / (r**2 + 0.5)
    def dT00_planeta(r):
        return -0.2 * r / (r**2 + 0.5)**2

    # Perfil Galáctico: gradiente extendido de largo alcance para las curvas
    def T00_galaxia(r):
        return 0.4 / (r + 1.0)
    def dT00_galaxia(r):
        return -0.4 / (r + 1.0)**2

    # Geometrías interiores (regulares en el núcleo)
    def A_int(r): return 1.0
    def dA_int(r): return 0.0
    def B_int(r): return 1.0
    def dB_int(r): return 0.0

    # 3. SISTEMA DINÁMICO TENSORIAL PURO
    def evaluar_geodesicas(tau, estado, tipo):
        t, r, theta, phi, dt, dr, dtheta, dphi = estado
        if r < 0.1: r = 0.1  # Regularización física en el horizonte
        
        T00 = T00_planeta(r) if tipo == 'planeta' else T00_galaxia(r)
        dT00 = dT00_planeta(r) if tipo == 'planeta' else dT00_galaxia(r)
        
        sigma = 1.0 / (1.0 + T00 / K_0)
        A_sch = 1.0 - (2.0 * G * M) / (c**2 * r)
        B_sch = 1.0 / A_sch if abs(A_sch) > 1e-5 else 1e5
        
        A = sigma * A_sch + (1.0 - sigma) * A_int(r)
        B = sigma * B_sch + (1.0 - sigma) * B_int(r)
        
        dsigma = - (1.0 / (1.0 + T00 / K_0)**2) * (1.0 / K_0) * dT00
        dA_sch = (2.0 * G * M) / (c**2 * r**2)
        dB_sch = - dA_sch / (A_sch**2) if abs(A_sch) > 1e-5 else 0.0
        
        A_p = dsigma * A_sch + sigma * dA_sch - dsigma * A_int(r) + (1.0 - sigma) * dA_int(r)
        B_p = dsigma * B_sch + sigma * dB_sch - dsigma * B_int(r) + (1.0 - sigma) * dB_int(r)
        
        # Símbolos de Christoffel deducidos estrictamente
        G_t_tr = A_p / (2.0 * A)
        G_r_tt = A_p / (2.0 * B)
        G_r_rr = B_p / (2.0 * B)
        G_r_thth = -r / B
        G_r_phph = -r * (np.sin(theta)**2) / B
        
        G_th_rth = 1.0 / r
        G_th_phph = -np.sin(theta) * np.cos(theta)
        G_ph_rph = 1.0 / r
        G_ph_thph = 1.0 / np.tan(theta) if abs(np.sin(theta)) > 1e-5 else 0.0
        
        # Ecuaciones diferenciales de movimiento (Aceleraciones)
        d2t = -2.0 * G_t_tr * dt * dr
        d2r = - G_r_tt * (dt**2) - G_r_rr * (dr**2) - G_r_thth * (dtheta**2) - G_r_phph * (dphi**2)
        d2theta = -2.0 * G_th_rth * dr * dtheta - G_th_phph * (dphi**2)
        d2phi = -2.0 * G_ph_rph * dr * dphi - 2.0 * G_ph_thph * dtheta * dphi
        
        return [dt, dr, dtheta, dphi, d2t, d2r, d2theta, d2phi]

    # 4. EXPERIMENTO 1: ÓRBITA ATRAPADA (CALIBRACIÓN DE CONDICIONES INICIALES)
    print("[PROCESO] Ejecutando simulación de trayectoria planetaria ligada...")
    
    # Seteamos un radio inicial r = 8.0 en el plano ecuatorial
    r_ini = 8.0
    # Calculamos la velocidad angular exacta requerida para circularidad teórica en ese punto:
    # omega = dphi/dt = sqrt(A_p / (2*r))
    T00_i = T00_planeta(r_ini)
    dT00_i = dT00_planeta(r_ini)
    sigma_i = 1.0 / (1.0 + T00_i / K_0)
    A_sch_i = 1.0 - (2.0 * G * M) / (c**2 * r_ini)
    A_i = sigma_i * A_sch_i + (1.0 - sigma_i) * A_int(r_ini)
    dsigma_i = - (1.0 / (1.0 + T00_i / K_0)**2) * (1.0 / K_0) * dT00_i
    dA_sch_i = (2.0 * G * M) / (c**2 * r_ini**2)
    A_p_i = dsigma_i * A_sch_i + sigma_i * dA_sch_i - dsigma_i * A_int(r_ini)
    
    omega_circular = np.sqrt(abs(A_p_i / (2.0 * r_ini)))
    
    # Para inducir precesión elíptica (excentricidad), le damos un impulso ligeramente menor
    dphi_inicial = omega_circular * 0.92
    dt_inicial = 1.0 / np.sqrt(abs(A_i - r_ini**2 * dphi_inicial**2)) # Normalización del cuadrivelocidad g_mu_nu u^mu u^nu = -1
    
    # Estado inicial: [t, r, theta, phi, dt, dr, dtheta, dphi]
    estado_inicial = [0.0, r_ini, np.pi/2, 0.0, dt_inicial, 0.0, 0.0, dphi_inicial]
    
    tau_span = (0, 600)
    tau_evaluacion = np.linspace(0, 600, 6000)
    
    solucion = solve_ivp(
        lambda tau, y: evaluar_geodesicas(tau, y, 'planeta'),
        tau_span, estado_inicial, t_eval=tau_evaluacion, method='RK45', rtol=1e-8, atol=1e-10
    )
    
    r_sol = solucion.y[1]
    phi_sol = solucion.y[3]
    x_coords = r_sol * np.cos(phi_sol)
    y_coords = r_sol * np.sin(phi_sol)
    
    # 5. EXPERIMENTO 2: ANÁLISIS DE CURVA GALÁCTICA
    print("[PROCESO] Calculando perfiles cuánticos de velocidad galáctica...")
    radios = np.linspace(2.5, 40.0, 300)
    v_atraccion_energetica = []
    v_schwarzschild = []
    
    for r_g in radios:
        v_sch = np.sqrt(G * M / r_g)
        v_schwarzschild.append(v_sch)
        
        T00 = T00_galaxia(r_g)
        dT00 = dT00_galaxia(r_g)
        sigma = 1.0 / (1.0 + T00 / K_0)
        A_sch = 1.0 - (2.0 * G * M) / (c**2 * r_g)
        A = sigma * A_sch + (1.0 - sigma) * A_int(r_g)
        
        dsigma = - (1.0 / (1.0 + T00 / K_0)**2) * (1.0 / K_0) * dT00
        dA_sch = (2.0 * G * M) / (c**2 * r_g**2)
        A_p = dsigma * A_sch + sigma * dA_sch - dsigma * A_int(r_g)
        
        # Velocidad física medida por un observador local en órbita circular
        v_teoria = np.sqrt(abs(r_g * A_p / (2.0 * A)))
        v_atraccion_energetica.append(v_teoria)

    # 6. GRÁFICAS CIENTÍFICAS
    plt.figure(figsize=(13, 5.5))
    
    plt.subplot(1, 2, 1)
    plt.plot(x_coords, y_coords, color='darkblue', label='Órbita atrapada de la partícula')
    plt.plot(0, 0, 'ro', label='Centro Gravitatorio (M)')
    plt.title('Órbita Planetaria Calibrada (Atracción Energética)')
    plt.xlabel('Eje X')
    plt.ylabel('Eje Y')
    plt.grid(True, linestyle='--')
    plt.axis('equal')
    plt.legend()
    
    plt.subplot(1, 2, 2)
    plt.plot(radios, v_atraccion_energetica, 'r-', label='Atracción Energética (Tu Modelo)', linewidth=2.5)
    plt.plot(radios, v_schwarzschild, 'k--', label='Métrica Clásica (Schwarzschild)', linewidth=1.5)
    plt.title('Curva de Rotación de Velocidades')
    plt.xlabel('Radio (r)')
    plt.ylabel('Velocidad Orbital Tangencial (v)')
    plt.grid(True, linestyle='--')
    plt.legend()
    
    plt.tight_layout()
    print("[PROCESO] Mostrando los nuevos gráficos calibrados...")
    plt.show()

if __name__ == "__main__":
    simulador_calibrado_atraccion_energetica()
