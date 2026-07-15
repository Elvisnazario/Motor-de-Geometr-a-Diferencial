import numpy as np
import matplotlib.pyplot as plt

def simulacion_singularidad_regular():
    print("=======================================================================")
    print("  SIMULADOR DE ESPACIO-TIEMPO REGULAR: ATRACCIÓN ENERGÉTICA VS HAWKING")
    print("  Demostración de la Eliminación de Singularidades en Agujeros Negros")
    print("  Autor: Elvis Omar Nazario Espinoza")
    print("=======================================================================\n")
    
    # Parámetros físicos del colapso elástico
    M = 1.0         # Masa equivalente del cuerpo colapsado
    K_0 = 0.5       # Rigidez elástica del vacío (resorte cósmico)
    rho_0 = 1.5     # Densidad de acoplamiento central
    
    # Radios de escaneo, aproximándose al origen de forma logarítmica para ver r -> 0
    r = np.linspace(0.01, 5.0, 1000)
    
    # 1. MÉTRICA CLÁSICA DE SCHWARZSCHILD (Hawking)
    A_sch = 1.0 - (2.0 * M / r)
    
    # 2. MÉTRICA DE LA TEORÍA DE ATRACCIÓN ENERGÉTICA
    # T00 diverge en el centro como rho_0 / r^2
    T00 = rho_0 / (r**2)
    sigma = 1.0 / (1.0 + T00 / K_0)
    
    # A(r) = sigma * A_sch + (1 - sigma) * 1.0
    A_teoria = sigma * A_sch + (1.0 - sigma) * 1.0
    
    # 3. DERIVADA ANALÍTICA EXACTA Y ACELERACIÓN GEODÉSICA
    # Calculamos la aceleración radial instantánea para una partícula de prueba en reposo:
    # a(r) = -1/2 * A'(r) / A(r)
    # Derivando analíticamente A_teoria para el perfil T00 = rho_0 / r^2:
    # A_p = (2 * K_0 * r - 2 * M * K_0) / (K_0 * r^2 + rho_0) - 2 * K_0 * r * (K_0 * r^2 - 2 * M * K_0 * r + rho_0) / (K_0 * r^2 + rho_0)^2
    numerator = K_0 * (r**2) - 2.0 * M * K_0 * r + rho_0
    denominator = K_0 * (r**2) + rho_0
    
    # d(numerator)/dr = 2*K_0*r - 2*M*K_0
    d_num = 2.0 * K_0 * r - 2.0 * M * K_0
    # d(denominator)/dr = 2*K_0*r
    d_den = 2.0 * K_0 * r
    
    A_p = (d_num * denominator - numerator * d_den) / (denominator**2)
    aceleracion_radial = -0.5 * A_p / A_teoria
    
    # 4. ENCONTRAR EL RADIO MÍNIMO DE REBOTE (Donde la aceleración se vuelve positiva)
    # Buscamos el r donde la aceleración cruza de negativa (atracción) a positiva (repulsión)
    radios_repulsivos = r[aceleracion_radial > 0]
    r_rebote = radios_repulsivos[-1] if len(radios_repulsivos) > 0 else None

    print("-----------------------------------------------------------------------")
    print("[ANÁLISIS DE FRONTERA EN EL ORIGEN (r -> 0)]")
    print(f"-> Métrica de Schwarzschild en r=0.01: {A_sch[0]:.4f} (Divergencia al infinito)")
    print(f"-> Métrica de Atracción Energética en r=0.01: {A_teoria[0]:.4f} (Regular, converge a 1.0)")
    if r_rebote:
        print(f"-> ¡Umbral de Rebote Elástico detectado en r_mín = {r_rebote:.4f}!")
        print("   Por debajo de esta distancia, la gravedad colapsa y la aceleración")
        print("   se vuelve POSITIVA, empujando la materia hacia afuera.")
    print("-----------------------------------------------------------------------\n")

    # 5. GRAFICACIÓN DE LOS RESULTADOS COMPRENSIVOS
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    
    # Panel 1: Comparativa de Métricas (Atracción vs. Singularidad)
    ax1.plot(r, A_teoria, 'r-', linewidth=2.5, label='Atracción Energética (Métrica Regular)')
    ax1.plot(r, A_sch, 'b--', linewidth=1.5, label='Métrica Clásica de Schwarzschild (Hawking)')
    ax1.axhline(0, color='black', linestyle=':', alpha=0.5)
    ax1.axhline(1, color='green', linestyle='--', alpha=0.3, label='Espacio Plano Mínimo (A=1)')
    ax1.set_ylim(-5, 2)
    ax1.set_ylabel('Componente Temporal de la Métrica A(r)')
    ax1.set_title('Resolución de la Singularidad: Atracción Energética vs. Relatividad General')
    ax1.grid(True, linestyle='--')
    ax1.legend()
    
    # Panel 2: Aceleración Geodésica Radial (Fuerza Neta)
    ax2.plot(r, aceleracion_radial, 'g-', linewidth=2.5, label=r'Aceleración Geodésica Radial $a(r)$')
    ax2.axhline(0, color='black', linestyle='-', linewidth=1.2)
    ax2.fill_between(r, aceleracion_radial, 0, where=(aceleracion_radial < 0), color='blue', alpha=0.1, label='Régimen Atractivo (Gravedad)')
    ax2.fill_between(r, aceleracion_radial, 0, where=(aceleracion_radial > 0), color='red', alpha=0.15, label='Régimen Repulsivo (Vacío Elástico)')
    
    if r_rebote:
        ax2.axvline(r_rebote, color='red', linestyle=':', linewidth=2, label=f'Radio Mínimo r_mín = {r_rebote:.2f}')
        
    ax2.set_xlabel('Radio r (Unidades Geometrizadas)')
    ax2.set_ylabel('Aceleración Radial')
    ax2.set_ylim(-3, 3)
    ax2.grid(True, linestyle='--')
    ax2.legend()
    
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    simulacion_singularidad_regular()