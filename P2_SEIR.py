import numpy as np
from scipy.integrate import odeint
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt


# 1) Modelo SEIR
def seir_model(y, t, beta, sigma, gamma, N):
    S, E, I, R = y
    dSdt = -beta * S * I / N
    dEdt = beta * S * I / N - sigma * E
    dIdt = sigma * E - gamma * I
    dRdt = gamma * I
    return [dSdt, dEdt, dIdt, dRdt]


# 2) Simular los datos observados

N = 1000000
I0, E0, R0 = 10, 50, 0
S0 = N - I0 - E0 - R0
y0 = [S0, E0, I0, R0]

t = np.linspace(0, 160, 161)

beta_real = 0.30
sigma_real = 1/5.2
gamma_real = 1/10

sol = odeint(seir_model, y0, t, args=(beta_real, sigma_real, gamma_real, N))
I_real = sol[:, 2]

# Agregar ruido para simular observaciones
I_obs = I_real + np.random.normal(0, 200, size=len(I_real))



# 3) Función para curve_fit

def model_fit(t, beta, sigma, gamma):
    sol = odeint(seir_model, y0, t, args=(beta, sigma, gamma, N))
    return sol[:, 2]   # Solo compara I(t)


# 4) Ajuste de parámetros

p0 = [0.2, 1/6, 1/12]  # Valores iniciales razonables
params_opt, _ = curve_fit(model_fit, t, I_obs, p0=p0)

beta_fit, sigma_fit, gamma_fit = params_opt
print("Parámetros ajustados:")
print("β =", beta_fit)
print("σ =", sigma_fit)
print("γ =", gamma_fit)


# 5) Gráfica del ajuste
I_fit = model_fit(t, beta_fit, sigma_fit, gamma_fit)

plt.figure(figsize=(10,6))
plt.scatter(t, I_obs, s=10, color="gray", alpha=0.5, label="Datos observados (simulados)")
plt.plot(t, I_fit, color="red", linewidth=2, label="Modelo SEIR ajustado")
plt.xlabel("Tiempo (días)")
plt.ylabel("Individuos infecciosos")
plt.title("Ajuste de parámetros del modelo SEIR")
plt.legend()
plt.tight_layout()
plt.show()
