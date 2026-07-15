import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy.integrate import quad

def simulador_electromagnetismo_unificado():
    print("=======================================================================")
    print("   SISTEMA DE UNIFICACIÓN ELÁSTICA: ELECTRODINÁMICA DE LA ATRACCIÓN ENERGÉTICA")
    print("   Regularización de la Singularidad de Carga Puntual y Auto-Energía Finita")
    print("   Autor: Elvis Omar Nazario Espinoza")
    print("=======================================================================\n")
    
    # -------------------------------------------------------------------------
    # PARTE 1: DEDUCCIÓN SIMBÓLICA CON SYMPY
    # -------------------------------------------------------------------------
    print("")
    print("[1/2] Deduciendo simbólicamente la dualidad del Vacío Elástico...")
    
    E, E_c, eps_0, D = sp.symbols('E E_c eps_0 D', real=True, positive=True)
    
    # Lagrangian de acción de Born-Infeld/Nazario (dualidad elástica de saturación)
    L_EM = eps_0 * E_c**2 * (1 - sp.sqrt(1 - (E**2 / E_c**2)))
    
    # El desplazamiento D se deriva formalmente como la derivada parcial de L respecto al campo E
    D_derivado = sp.diff(L_EM, E)
    print(f" -> Densidad de Lagrangiano L  = {L_EM}")
    print(f" -> Desplazamiento D = dL/dE  = {sp.simplify(D_derivado)}")
    
    # Resolviendo la relación constitutiva dual para obtener E(D)
    # D = eps_0 * E / sqrt(1 - E^2/E_c^2)  --> E = D / (eps_0 * sqrt(1 + D^2 / D_c^2))
    # D_c = eps_0 * E_c
    D_c = eps_0 * E_c
    E_constitutivo = D / (eps_0 * sp.sqrt(1 + (D / D_c)**2))
    print(f" -> Relación constitutiva dual E(D) = {sp.simplify(E_constitutivo)}\n")
    
    # -------------------------------------------------------------------------
    # PARTE 2: SIMULACIÓN NUMÉRICA Y AUTO-ENERGÍA DE LA PARTÍCULA
    # -------------------------------------------------------------------------
    print("")
    print("[2/2] Calculando auto-energía y regularización radial del electrón...")
    
    # Constantes en unidades normalizadas
    q = 1.0            # Carga elemental
    epsilon_0 = 1.0    # Permitividad del vacío blando
    K_0 = 0.5          # Rigidez elástica fundamental del vacío cuántico (E_c^2 * eps_0 / 2)
    
    # Campo crítico de saturación elástica
    E_critical = np.sqrt(2.0 * K_0 / epsilon_0)
    D_critical = epsilon_0 * E_critical
    
    # Radio característico de transición de la partícula r_0 = sqrt(q / (4 * pi * D_critical))
    r_0 = np.sqrt(q / (4.0 * np.pi * D_critical))
    print(f" -> Campo eléctrico crítico E_c = {E_critical:.4f}")
    print(f" -> Radio de transición elástica de la carga r_0 = {r_0:.4f}")
    
    # Vector radial
    r = np.linspace(0.01, 5.0, 1000)
    
    # 1. Campo de Coulomb clásico (diverge como 1/r^2)
    E_coulomb = q / (4.0 * np.pi * epsilon_0 * r**2)
    
    # 2. Campo elástico unificado de la Atracción Energética
    # E(r) = q / (4 * pi * eps_0 * sqrt(r^4 + r_0^4))
    E_regular = q / (4.0 * np.pi * epsilon_0 * np.sqrt(r**4 + r_0**4))
    
    # 3. Potenciales Electrostáticos V(r)
    # V_coulomb diverge como 1/r
    V_coulomb = q / (4.0 * np.pi * epsilon_0 * r)
    
    # V_regular se integra numéricamente desde r hasta un radio asintótico lejano (R_max = 100)
    V_regular = []
    for r_val in r:
        val, _ = quad(lambda x: q / (4.0 * np.pi * epsilon_0 * np.sqrt(x**4 + r_0**4)), r_val, 100.0)
        V_regular.append(val)
    V_regular = np.array(V_regular)
    
    # 4. Densidad de Energía Integrada de Volumen (4 * pi * r^2 * u(r))
    # Para Coulomb: diverge catastróficamente en r -> 0
    u_coulomb_vol = 4.0 * np.pi * r**2 * (0.5 * epsilon_0 * E_coulomb**2)
    
    # Para la Atracción Energética: densidad de energía elástica no lineal
    # u(r) = K_0 * ( 1 / sqrt(1 - E^2/E_c^2) - 1 )  en la representación de Euler-Lagrange dual
    # que equivale exactamente en términos del campo regularizado a:
    # u(r) = K_0 * ( sqrt(1 + D^2 / D_c^2) - 1 )  con D = q / (4 * pi * r^2)
    D_val = q / (4.0 * np.pi * r**2)
    u_regular_dens = K_0 * (np.sqrt(1.0 + (D_val / D_critical)**2) - 1.0)
    u_regular_vol = 4.0 * np.pi * r**2 * u_regular_dens
    
    # Integración de la auto-energía total de la partícula cargada (U_total)
    # U = \int_0^\infty 4 * pi * r^2 * u(r) dr
    def integrando_energia(x):
        D_x = q / (4.0 * np.pi * x**2)
        u_x = K_0 * (np.sqrt(1.0 + (D_x / D_critical)**2) - 1.0)
        return 4.0 * np.pi * x**2 * u_x
        
    auto_energia_total, _ = quad(integrando_energia, 0.0, 100.0)
    
    print("-----------------------------------------------------------------------")
    print(f" -> Campo Eléctrico Regular en r=0.01:      {E_regular[0]:.4f}  (Coulomb: {E_coulomb[0]:.2f})")
    print(f" -> Potencial Electrostático en r=0.01:   {V_regular[0]:.4f}  (Coulomb: {V_coulomb[0]:.2f})")
    print(f" -> Auto-Energía Total de la Partícula:   {auto_energia_total:.6f} J (¡PERFECTAMENTE FINITA!)")
    print("-----------------------------------------------------------------------\n")
    
    # -------------------------------------------------------------------------
    # PARTE 3: VISUALIZACIÓN GRÁFICA MULTI-PANEL
    # -------------------------------------------------------------------------
    print("")
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 11), sharex=True)
    
    # Panel 1: Campo Eléctrico E(r)
    ax1.plot(r, E_regular, 'r-', linewidth=2.5, label='Campo Eléctrico (Atracción Energética)')
    ax1.plot(r, E_coulomb, 'b--', linewidth=1.5, label='Campo de Coulomb Clásico (Divergente)')
    ax1.set_ylabel('Campo Eléctrico E(r)')
    ax1.set_title('Unificación de Fuerzas: Electrodinámica Regular en el Vacío Elástico')
    ax1.set_ylim(0, 1.2 * E_critical)
    ax1.grid(True, linestyle='--')
    ax1.legend()
    
    # Panel 2: Potencial Electrostático V(r)
    ax2.plot(r, V_regular, 'r-', linewidth=2.5, label='Potencial Regular (Atracción Energética)')
    ax2.plot(r, V_coulomb, 'b--', linewidth=1.5, label='Potencial de Coulomb Clásico (Divergente)')
    ax2.set_ylabel('Potencial Eléctrico V(r)')
    ax2.set_ylim(0, 1.5 * V_regular[0])
    ax2.grid(True, linestyle='--')
    ax2.legend()
    
    # Panel 3: Densidad de Energía Integrada por Capas (4 * pi * r^2 * u(r))
    ax3.plot(r, u_regular_vol, 'g-', linewidth=2.5, label='Densidad de Capa (Atracción Energética)')
    ax3.plot(r, u_coulomb_vol, 'b--', linewidth=1.5, label='Densidad de Capa de Coulomb (Divergente)')
    ax3.set_xlabel('Radio r (Escala de Carga)')
    ax3.set_ylabel(r'Energía de Capa $4\pi r^2 u(r)$')
    ax3.set_ylim(0, 1.2 * np.max(u_regular_vol))
    ax3.grid(True, linestyle='--')
    ax3.legend()
    
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    simulador_electromagnetismo_unificado()
