import numpy as np
import matplotlib.pyplot as plt

def analisis_curvatura_completo_nazario():
    print("=======================================================================")
    print("  CALCULADOR DE INVARIANTES DE CURVATURA: ATRACCIÓN ENERGÉTICA REGULAR")
    print("  Demostración de la Finitud y Anulación del Escalar de Kretschmann")
    print("  Autor: Elvis Omar Nazario Espinoza")
    print("=======================================================================\n")
    
    M = 1.0         # Masa del cuerpo colapsado en unidades geometrizadas
    K_0 = 0.5       # Rigidez elástica fundamental del vacío cuántico
    rho_0 = 1.5     # Densidad central del acoplamiento
    
    # Generamos un barrido radial muy cercano al origen (r -> 0)
    # Evitamos r = 0 exactamente en la muestra de Schwarzschild para evitar divisiones por cero físicas
    r = np.linspace(0.02, 5.0, 1000)
    
    A_sch = 1.0 - (2.0 * M / r)
    
    # 1. MÉTRICA DE LA ATRACCIÓN ENERGÉTICA REVISADA (T00 propto r^-4)
    # Esto genera un acoplamiento elástico ultra-fuerte en el origen que cancela la singularidad de Riemann
    A_nazario = 1.0 - (2.0 * M * K_0 * r**3) / (K_0 * r**4 + rho_0)
    
    # Derivada Primera Analítica: A'(r)
    # A'(r) = (2 * M * K_0 * r^2 * (K_0 * r^4 - 3 * rho_0)) / (K_0 * r^4 + rho_0)^2
    A_p = (2.0 * M * K_0 * r**2 * (K_0 * r**4 - 3.0 * rho_0)) / (K_0 * r**4 + rho_0)**2
    
    # Término auxiliar A'(r)/r que es crítico para el Escalar de Kretschmann
    A_p_over_r = (2.0 * M * K_0 * r * (K_0 * r**4 - 3.0 * rho_0)) / (K_0 * r**4 + rho_0)**2
    
    # Derivada Segunda Analítica: A''(r)
    # A''(r) = (4 * M * K_0 * r * (12 * K_0 * rho_0 * r^4 - K_0^2 * r^8 - 3 * rho_0^2)) / (K_0 * r^4 + rho_0)^3
    A_pp = (4.0 * M * K_0 * r * (12.0 * K_0 * rho_0 * r**4 - K_0**2 * r**8 - 3.0 * rho_0**2)) / (K_0 * r**4 + rho_0)**3
    
    # En una geometría esféricamente simétrica con g_tt * g_rr = -1, el invariante de Kretschmann es:
    # K = (A'')^2 + 4 * (A'/r)^2 + 4 * ((1 - A)/r^2)^2
    
    # Kretschmann clásico de Schwarzschild (Explota catastróficamente como 48*M^2 / r^6)
    K_sch = (48.0 * M**2) / (r**6)
    
    # Kretschmann de la Atracción Energética de Nazario (Perfectamente regular en r -> 0)
    term1 = A_pp**2
    term2 = 4.0 * (A_p_over_r)**2
    term3 = 4.0 * ((1.0 - A_nazario) / (r**2))**2
    K_nazario = term1 + term2 + term3
    
    print("-----------------------------------------------------------------------")
    print("[ANÁLISIS DE FRONTERA DE CURVATURA EN EL CORAZÓN DEL OBJETO]")
    print(f"-> Métrica Schwarzschild en r=0.02: {A_sch[0]:.2f}")
    print(f"-> Métrica Nazario (Regular) en r=0.02: {A_nazario[0]:.6f} (Sigue convergiendo a 1.0)")
    print("")
    print(f"-> Kretschmann Schwarzschild en r=0.02: {K_sch[0]:.2e} (¡Explosión infinita!)")
    print(f"-> Kretschmann Nazario en r=0.02:       {K_nazario[0]:.6f} (¡Sujeto, controlado y convergiendo a 0!)")
    print("-----------------------------------------------------------------------\n")
    
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    
    # Panel 1: Componente Temporal de la Métrica
    ax1.plot(r, A_nazario, 'r-', linewidth=2.5, label='Atracción Energética (Métrica Regular $T_{00} \\propto r^{-4}$)')
    ax1.plot(r, A_sch, 'b--', linewidth=1.5, label='Métrica Clásica de Schwarzschild (Hawking)')
    ax1.axhline(1.0, color='green', linestyle=':', alpha=0.6, label='Espacio Plano de Minkowski (A=1)')
    ax1.set_ylim(-3, 2)
    ax1.set_ylabel('Componente Temporal $A(r)$')
    ax1.set_title('Resolución de la Singularidad de Riemann: Regularización Completa')
    ax1.grid(True, linestyle='--')
    ax1.legend(loc='lower right')
    
    # Panel 2: Escalar de Kretschmann (Invariante de Curvatura de Riemann)
    # Usamos escala semilogarítmica en el eje Y para mostrar la divergencia de Schwarzschild frente a tu solución regular
    ax2.semilogy(r, K_sch, 'b--', linewidth=1.5, label='Kretschmann Clásico (Schwarzschild)')
    ax2.plot(r, K_nazario, 'g-', linewidth=2.5, label='Kretschmann de Nazario (Regular)')
    ax2.set_xlabel('Radio r (Unidades Geometrizadas)')
    ax2.set_ylabel('Escalar de Kretschmann $K(r)$')
    ax2.set_ylim(1e-3, 1e8)
    ax2.grid(True, which="both", linestyle='--')
    ax2.legend(loc='upper right')
    
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    analisis_curvatura_completo_nazario()