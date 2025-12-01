import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import odeint

def sistema(P, t, params):
    # P = [P, H, M]  planta, herbívoro, mutualista/polinizador
    P_planta, H, M = P
    rP, Kp, rH, Kh, rM, Km, alpha, beta, gamma, delta, epsilon, zeta = params

    # Semisaturaciones típicas (h1 = h2 = 1) como en Hernández et al.
    h1 = 1.0   # saturación mutualismo
    h2 = 1.0   # saturación herbivoría

    # Términos saturantes del paper
    mutualismo = alpha * P_planta * M / (1 + h1 * P_planta)
    herbivoria = beta * P_planta * H / (1 + h2 * P_planta)

    beneficio_H = delta * P_planta * H / (1 + h2 * P_planta)
    beneficio_M = epsilon * P_planta * M / (1 + h1 * P_planta)

    # Ecuaciones del paper
    dPdt = rP * P_planta * (1 - P_planta / Kp) + mutualismo - herbivoria
    dHdt = beneficio_H - gamma * H
    dMdt = beneficio_M - zeta * M

    return [dPdt, dHdt, dMdt]


# Parámetros iniciales ― se pueden modificar para analizar cómo varía el sistema
params = {
    'rP': 1.0,  # tasa de crecimiento de planta
    'Kp': 100,  # capacidad de carga planta
    'rH': 0.5,  # tasa de crecimiento herbívoro
    'Kh': 50,  # capacidad de carga herbívoro
    'rM': 0.7,  # tasa de crecimiento mutualista
    'Km': 80,  # capacidad de carga mutualista
    'alpha': 0.02,  # efecto mutualista planta - polinizador
    'beta': 0.1,  # tasa de consumo de planta por herbívoro
    'gamma': 0.02,  # competencia / auto-limite del herbívoro
    'delta': 0.05,  # beneficio del herbívoro al alimentarse
    'epsilon': 0.03,  # beneficio del mutualista por planta
    'zeta': 0.05  # mortalidad natural del mutualista
}

# Convertir a tuplas para odeint
param_list = list(params.values())

# Condiciones iniciales
P0 = [50, 10, 10]  # planta, herbívoro, mutualista

# Tiempo de simulación
t = np.linspace(0, 200, 1000)

# Resolver ODE
sol = odeint(sistema, P0, t, args=(param_list,))

# Graficar
plt.figure(figsize=(10, 6))
plt.plot(t, sol[:, 0], label='Planta (P)', color='green')
plt.plot(t, sol[:, 1], label='Herbívoro (H)', color='brown')
plt.plot(t, sol[:, 2], label='Mutualista / Polinizador (M)', color='purple')
plt.xlabel('Tiempo')
plt.ylabel('Densidad / población relativa')
plt.title('Dinámica planta–herbívoro–mutualista')
plt.legend()
plt.grid(True)
plt.show()
