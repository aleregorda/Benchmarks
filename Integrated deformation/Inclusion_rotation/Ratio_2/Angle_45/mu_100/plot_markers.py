import os
import sys
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

# ==============================================================================
# SCRIPT PER IL PLOT DEI MARCATORI (.NC) DI FALCON
# ==============================================================================

# Se il file viene passato da riga di comando (es. python plot_markers.py Markers.02000.nc),
# usa quello, altrimenti usa il file di default.
FILE_PATH = sys.argv[1] if len(sys.argv) > 1 else "FALCON/output_18/Solution/Markers_nc/"
FILE_NAME = "Markers.00025.nc"
FILE = FILE_PATH + FILE_NAME

# Personalizzazione Colori (per i 2 tipi di materiale)
COLOR_MAP = {
    0: "#888888", # Tipo 0: Matrice (Grigio)
    1: "#d95f02", # Tipo 1: Incluso 1 (Arancione)
    2: "#1f77b4", # Tipo 2: Blu
    3:"#2ca02c", #Tipo 3: Verde
    4: "#e31a1c", # Tipo 4: Rosso
    5: "#9467bd", # Tipo 5: Viola
    6: "#e6ab02", # Tipo 6: Giallo / Ocra
    7: "#a65628", # Tipo 7: Marrone
    8: "#e377c2", # Tipo 8: Rosa / Magenta
}
LABEL_MAP = {
    0: "Matrice (Tipo 0)",
    1: "Incluso (Tipo 1)",
}

# Parametri grafici
MARKER_SIZE = 1.5  # Dimensione dei punti (con 250k marcatori, 1-2 è ideale)
ALPHA = 0.8        # Trasparenza (0.0 = invisibile, 1.0 = opaco)

# Check esistenza file
if not os.path.exists(FILE):
    print(f"Errore: Il file '{FILE}' non è stato trovato nella cartella corrente!")
    sys.exit(1)

print(f"Caricamento dati da: {FILE} ...")

with Dataset(FILE, mode="r") as nc:
    # Caricamento coordinate e materiale
    x = nc.variables["X_marc"][:]
    y = nc.variables["Y_marc"][:]
    mat_type = nc.variables["type"][:]

    # Estrazione del tempo dai global attributes (se presente)
    time_val = None
    for attr in nc.ncattrs():
        if "time" in attr.lower():
            time_val = getattr(nc, attr)
            break

# Creazione del Plot
fig, ax = plt.subplots(figsize=(8, 8), dpi=150)

unique_types = np.unique(mat_type)

for t in unique_types:
    mask = mat_type == t
    color = COLOR_MAP.get(t, "#333333")
    label = LABEL_MAP.get(t, f"Materiale Tipo {t}")

    ax.scatter(
        x[mask],
        y[mask],
        s=MARKER_SIZE,
        c=color,
        label=f"{label} (n={np.sum(mask)})",
        alpha=ALPHA,
        edgecolors="none",
        rasterized=True,
    )

ax.set_aspect("equal", adjustable="box")
ax.set_xlabel("X", fontsize=12, fontweight="bold")
ax.set_ylabel("Y", fontsize=12, fontweight="bold")

title_str = f"Distribuzione Marcatori - {os.path.basename(FILE_PATH)}"
if time_val is not None:
    title_str += f" (Tempo: {time_val:.3f})"
ax.set_title(title_str, fontsize=13, fontweight="bold", pad=12)

ax.grid(True, linestyle=":", alpha=0.5)
legend = ax.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=10)

for handle in legend.legend_handles:
    handle.set_sizes([30.0])

plt.tight_layout()

# Salvataggio automatico dell'immagine ed esecuzione display
output_img = os.path.splitext(FILE_NAME)[0] + ".pdf"
fig.savefig(output_img, dpi=100, bbox_inches="tight")
print(f"Grafico salvato con successo come: {output_img}")