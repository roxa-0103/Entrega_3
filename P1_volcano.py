import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# --------------------------
# 1) Cargar archivo Excel
# --------------------------
df = pd.read_excel("Table 4.xls",
                   sheet_name="Table S3-DEG-cell",
                   header=2)

# Convertir columnas numéricas
df["logFC"] = pd.to_numeric(df["logFC"], errors="coerce")
df["PValue"] = pd.to_numeric(df["PValue"], errors="coerce")
df["FDR"] = pd.to_numeric(df["FDR"], errors="coerce")


# 2) Clasificación
up = (df["logFC"] > 1) & (df["FDR"] < 0.05)
down = (df["logFC"] < -1) & (df["FDR"] < 0.05)
nonsig = ~(up | down)

n_up = up.sum()
n_down = down.sum()


# 3) Volcano Plot

plt.figure(figsize=(10, 6))

# Puntos no significativos
plt.scatter(
    df.loc[nonsig, "logFC"],
    -np.log10(df.loc[nonsig, "PValue"]),
    color="lightgray",
    s=20,
    alpha=0.6
)

# Down
plt.scatter(
    df.loc[down, "logFC"],
    -np.log10(df.loc[down, "PValue"]),
    color="blue",
    s=25,
    alpha=0.9,
    label=f"Down-regulated genes: {n_down}"
)

# Up
plt.scatter(
    df.loc[up, "logFC"],
    -np.log10(df.loc[up, "PValue"]),
    color="red",
    s=25,
    alpha=0.9,
    label=f"Up-regulated genes: {n_up}"
)

# Líneas de corte
plt.axvline(-1, color="gray", linestyle="--")
plt.axvline(1, color="gray", linestyle="--")
plt.axhline(-np.log10(0.05), color="gray", linestyle="--")

# Cambiar ticks del eje Y
plt.yticks([0, 5, 10, 15])

plt.xlabel("Log2 (Fold change)")
plt.ylabel("-Log10 (P-value)")
plt.title("Volcano Plot — Reproducido de Wu et al., 2022")

plt.legend()
plt.tight_layout()
plt.show()
