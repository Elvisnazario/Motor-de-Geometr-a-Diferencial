import sympy as sp
import time

def calcular_geodesicas_puras_atraccion_energetica():
    print("=======================================================================")
    print(" CÁLCULO MATEMÁTICO PURO DE GEODÉSICAS - ATRACCIÓN ENERGÉTICA")
    print(" Autor: Elvis Omar Nazario Espinoza")
    print("=======================================================================\n")
    
    # 1. DEFINICIÓN DEL ESPACIO-TIEMPO (Coordenadas estándar de Schwarzschild)
    t, r, theta, phi = sp.symbols('t r theta phi')
    coordenadas = [t, r, theta, phi]
    
    # Parámetros físicos constantes
    G, c, M = sp.symbols('G c M', positive=True)
    K_0 = sp.symbols('K_0', positive=True)
    
    # Componentes dinámicas de la partícula (Velocidades dx^mu/dtau)
    dt = sp.symbols('dt')
    dr = sp.symbols('dr')
    dtheta = sp.symbols('dtheta')
    dphi = sp.symbols('dphi')
    velocidades = [dt, dr, dtheta, dphi]
    
    # 2. DEFINICIÓN FORMAL DE TUS POSTULADOS (Métrica Exacta)
    A_int = sp.Function('A_int')(r)
    B_int = sp.Function('B_int')(r)
    T_00 = sp.Function('T_00')(r)
    
    A_sch = 1 - (2 * G * M) / (c**2 * r)
    B_sch = 1 / A_sch
    
    # Función constitutiva de acoplamiento elástico sigma(E)
    sigma = 1 / (1 + (T_00 / K_0))
    
    # Componentes de la métrica unificada de tu teoría
    g00 = -(sigma * A_sch + (1 - sigma) * A_int)
    g11 = sigma * B_sch + (1 - sigma) * B_int
    g22 = r**2
    g33 = r**2 * sp.sin(theta)**2
    
    # Representación matricial de la Métrica Covariante (g_mu_nu)
    g_covariante = sp.Matrix([
        [g00, 0, 0, 0],
        [0, g11, 0, 0],
        [0, 0, g22, 0],
        [0, 0, 0, g33]
    ])
    
    print("[PROCESO] Invirtiendo la matriz métrica para obtener el sector contravariante...")
    # g^mu_nu es estrictamente la inversa algebraica de g_mu_nu (100% formal)
    g_contravariante = g_covariante.inv()
    
    print("[PROCESO] Calculando Símbolos de Christoffel analíticos puros...")
    t_inicio = time.time()
    
    # Inicializar contenedor de los símbolos de Christoffel (Gamma^mu_alpha_beta)
    # Dimensión: 4x4x4
    Gamma = [[[0 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    
    # Ecuación analítica estricta de los símbolos de Christoffel:
    # Gamma^mu_alpha_beta = 0.5 * g^mu_nu * ( d(g_nu_beta)/dx^alpha + d(g_nu_alpha)/dx^beta - d(g_alpha_beta)/dx^nu )
    for mu in range(4):
        for alpha in range(4):
            for beta in range(4):
                suma_indices = 0
                for nu in range(4):
                    if g_contravariante[mu, nu] != 0:
                        # Derivadas parciales analíticas de SymPy aplicadas directamente
                        dg_beta = sp.diff(g_covariante[nu, beta], coordenadas[alpha])
                        dg_alpha = sp.diff(g_covariante[nu, alpha], coordenadas[beta])
                        dg_nu = sp.diff(g_covariante[alpha, beta], coordenadas[nu])
                        
                        suma_indices += g_contravariante[mu, nu] * (dg_beta + dg_alpha - dg_nu)
                # Almacenamos el símbolo simplificado
                Gamma[mu][alpha][beta] = sp.simplify(0.5 * suma_indices)
                
    # 3. CONSTRUCCIÓN DE LAS ACELERACIONES GEODÉSICAS EXACTAS
    # d²x^mu / dtau² = - Gamma^mu_alpha_beta * (dx^alpha/dtau) * (dx^beta/dtau)
    aceleraciones = []
    for mu in range(4):
        eq_movimiento = 0
        for alpha in range(4):
            for beta in range(4):
                eq_movimiento -= Gamma[mu][alpha][beta] * velocidades[alpha] * velocidades[beta]
        aceleraciones.append(sp.simplify(eq_movimiento))
        
    t_fin = time.time()
    print(f"✔ [ÉXITO] Geodésicas calculadas rigurosamente en {t_fin - t_inicio:.2f} segundos.\n")
    
    # 4. DESPLIEGUE GEOMÉTRICO EN CONSOLA
    print("=======================================================================")
    print(" ACELERACIONES ORBITALES MATEMÁTICAMENTE PURAS (SIN REMIENDOS)")
    print("=======================================================================")
    
    nombres_dimensiones = ["TEMPORAL (d²t/dtau²)", "RADIAL CRUCIAL (d²r/dtau²)", "POLAR (d²theta/dtau²)", "ACIMUTAL (d²phi/dtau²)"]
    
    for i in range(4):
        print(f"\n> [DIMENSIÓN {i}] COMPONENTE {nombres_dimensiones[i]}:")
        sp.pprint(aceleraciones[i])
        print("-" * 70)
        
    print("=======================================================================")

if __name__ == "__main__":
    calcular_geodesicas_puras_atraccion_energetica()