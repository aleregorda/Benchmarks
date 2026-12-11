#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
===============================================================================
SCRIPT PER ESTRAZIONE E ANALISI PRESSIONE, ERRORE RMS E OVERSHOOT (FALCON)
===============================================================================
Questo script legge i file NetCDF ('Markers.00000.nc') generati dal solutore
FALCON, estrae i marcatori con le coordinate (X, Y) e la pressione (Press),
e li confronta quantitativamente con la soluzione analitica di Schmid & Podladchikov (2003)
calcolando le metriche di errore e overshoot definite in Deubelbeiss & Kaus (2008).

Metriche calcolate:
  1. Soluzione analitica di pressione quadrupolare P_ana(r, theta)
  2. Errore RMS relativo globale L2 della pressione (Deubelbeiss & Kaus 2008, Eq. 46)
  3. Pressure Overshoot percentuale all'interfaccia (Deubelbeiss & Kaus 2008, Eq. 47)
  4. Generazione automatica di tabelle riassuntive e grafico di convergenza RMS.

Requisiti: netCDF4 (o h5py / xarray), numpy, pandas, matplotlib
Uso: python3 extract_rms_overshoot.py [cartella_o_file_nc]
===============================================================================
"""

import os
import sys
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ============================================================================
# CONFIGURAZIONE - Modifica qui i nomi dei file di output
# ============================================================================
OUTPUT_TXT = 'results_table.txt'
OUTPUT_CSV = 'results_data.csv'
# ============================================================================

def read_nc_markers(nc_path):
    data = {}
    from netCDF4 import Dataset
    with Dataset(nc_path, 'r') as nc:
        data['x'] = np.array(nc.variables['X_marc'][:], dtype=float)
        data['y'] = np.array(nc.variables['Y_marc'][:], dtype=float)
        data['press'] = np.array(nc.variables['Press'][:], dtype=float)
        data['visc'] = np.array(nc.variables['Visc'][:], dtype=float) if 'Visc' in nc.variables else None
        data['type'] = np.array(nc.variables['type'][:], dtype=int) if 'type' in nc.variables else None
        return data

def extract_dof_from_solution(nc_filepath):
    """
    Estrae i gradi di libertà dal file Solution.00000.nc.
    DOF = X_nodes * Y_nodes * 2
    Legge dal gruppo 'Nodes' le dimensioni X_nodes e Y_nodes
    Ritorna None se non riesce a estrarre
    """
    try:
        from netCDF4 import Dataset
        # Il file Solution.00000.nc si trova nella stessa cartella del Markers.00000.nc
        # Percorso: .../Solution_nc/Solution.00000.nc
        solution_path = nc_filepath.replace('Markers_nc/Markers.00000.nc', 'Solution_nc/Solution.00000.nc')
        
        if not os.path.exists(solution_path):
            return None
        
        with Dataset(solution_path, 'r') as nc:
            # Accedi al gruppo 'Nodes'
            if 'Nodes' in nc.groups:
                nodes_group = nc.groups['Nodes']
                if 'X_nodes' in nodes_group.dimensions and 'Y_nodes' in nodes_group.dimensions:
                    x_nodes = len(nodes_group.dimensions['X_nodes'])
                    y_nodes = len(nodes_group.dimensions['Y_nodes'])
                    dof = x_nodes * y_nodes * 2
                    return dof
    except Exception as e:
        pass
    
    return None

def compute_analytical_pressure(x, y, xc=0.5, yc=0.5, rc=0.15, mu_m=1.0, mu_c=1000.0, gamma_dot=1.0):
    """
    Calcola la soluzione analitica della pressione di Schmid & Podladchikov (2003)
    per un incluso circolare rigido/viscoso soggetto a semplice taglio.

    - All'interno del clasto (r <= rc): P_ana = 0 Pa
    - Nella matrice (r > rc): P_ana = -2 * mu_m * gamma_dot * ((mu_c - mu_m)/(mu_c + mu_m)) * (rc/r)^2 * sin(2*theta)
    """
    dx = x - xc
    dy = y - yc
    r = np.sqrt(dx**2 + dy**2)
    theta = np.arctan2(dy, dx)

    p_ana = np.zeros_like(r)
    mask_matrix = (r > rc)

    # Fattore di ampiezza teorica (per mu_c >> mu_m, (mu_c-mu_m)/(mu_c+mu_m) -> 1.0)
    factor = -2.0 * mu_m * gamma_dot * ((mu_c - mu_m) / (mu_c + mu_m))
    p_ana[mask_matrix] = factor * ((rc / r[mask_matrix])**2) * np.sin(2.0 * theta[mask_matrix])

    return p_ana


def evaluate_pressure_metrics(nc_filepath, rc=0.15, mu_m=1.0, mu_c=1000.0, gamma_dot=1.0):
    """
    Esegue l'analisi quantitativa completa di un file NetCDF:
    - RMS error globale L2 (Eq. 46, Deubelbeiss & Kaus 2008)
    - Overshoot di pressione (Eq. 47, Deubelbeiss & Kaus 2008)
    """
    nc_data = read_nc_markers(nc_filepath)
    x, y, p_num = nc_data['x'], nc_data['y'], nc_data['press']

    # Determinazione centroide clasto
    if nc_data['type'] is not None and np.sum(nc_data['type'] != 1) > 0:
        mask_clast = (nc_data['type'] != 1)
        xc, yc = np.mean(x[mask_clast]), np.mean(y[mask_clast])
    else:
        xc, yc = 0.0, 0.0

    # Pressione analitica teorica
    p_ana = compute_analytical_pressure(x, y, xc=xc, yc=yc, rc=rc, mu_m=mu_m, mu_c=mu_c, gamma_dot=gamma_dot)

    # 1. Errore RMS relativo L2 (Deubelbeiss & Kaus 2008)
    diff = p_num - p_ana
    rms_error = np.sqrt(np.sum(diff**2) / np.sum(p_ana**2))

    # 2. Overshoot di Pressione (Deubelbeiss & Kaus 2008)
    p_max_num = np.max(np.abs(p_num))
    p_max_ana = np.max(np.abs(p_ana))
    if p_max_ana < 1e-12:
        p_max_ana = 2.0 * mu_m * gamma_dot  # Valore nominale teorico = 2.0 Pa

    overshoot_pct = ((p_max_num - p_max_ana) / p_max_ana) * 100.0
    overshoot_abs = (p_max_num - p_max_ana) / p_max_ana
    
    # Estrai DOF dal file Solution.00000.nc
    dof = extract_dof_from_solution(nc_filepath)

    return {
        'filepath': nc_filepath,
        'filename': os.path.basename(nc_filepath),
        'n_markers': len(x),
        'rms_error': rms_error,
        'rms_pct': rms_error * 100.0,
        'p_max_num': p_max_num,
        'p_max_ana': p_max_ana,
        'overshoot_pct': overshoot_pct,
        'overshoot_abs': overshoot_abs,
        'dof': dof
        }

def generate_benchmark_summary(results_list, output_txt):
    """
    Stampa la tabella riassuntiva e salva i risultati in un file txt.
    Contiene: RMS, P_max, Overshoot, Nome cartella
    """
    df = pd.DataFrame(results_list)
    
    # Estrai il nome della cartella principale (quella con il nome della risoluzione tipo "mu_1000_rc=0.15_100x100")
    df['folder_name'] = df['filepath'].apply(lambda x: os.path.basename(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(x)))))))


    table_header = f"{'Cartella':<30} | {'RMS':<10} | {'P_max (Pa)':<12} | {'Overshoot':<13}"
    separator = "-" * 70

    print("\n" + "="*70)
    print(" RISULTATI ANALISI PRESSIONE")
    print("="*70)
    print(table_header)
    print(separator)

    table_lines = []
    for idx, row in df.iterrows():
        folder = row['folder_name']
        line = f"{folder:<30} | {row['rms_error']:>8.3f} | {row['p_max_num']:>10.3f} | {row['overshoot_abs']:>11.3f}"
        print(line)
        table_lines.append(line)
    
    print("="*70 + "\n")

    # Salva in file txt
    with open(output_txt, 'w') as f:
        f.write("="*70 + "\n")
        f.write(" RISULTATI ANALISI PRESSIONE\n")
        f.write("="*70 + "\n")
        f.write(table_header + "\n")
        f.write(separator + "\n")
        for line in table_lines:
            f.write(line + "\n")
        f.write("="*70 + "\n")
    
    print(f"✅ Risultati salvati in: {os.path.abspath(output_txt)}")


def generate_plot_data(results_list, output_csv):
    """
    Salva i dati in formato CSV per il plot.
    Colonne: DOF, RMS, P_max, Overshoot
    """
    df = pd.DataFrame(results_list)
    
    # Filtra solo i risultati con DOF disponibile e ordina per DOF
    df_plot = df[df['dof'].notna()].copy()
    df_plot = df_plot.sort_values('dof')
    
    if len(df_plot) > 0:
        # Salva il CSV con le colonne richieste
        output_data = df_plot[['dof', 'rms_error', 'p_max_num', 'overshoot_abs']].copy()
        output_data.columns = ['DOF', 'RMS', 'P_max', 'Overshoot']
        output_data.to_csv(output_csv, index=False)
        print(f"✅ Dati per plot salvati in: {os.path.abspath(output_csv)}")
        print(f"   Formato: DOF, RMS (assoluto), P_max (Pa), Overshoot (assoluto)")
    else:
        print("⚠️  Nessun dato con DOF disponibile per il plot.")


def main():
    target_path = sys.argv[1] if len(sys.argv) > 1 else '.'
    target_path = os.path.abspath(target_path)
    
    if os.path.isfile(target_path):
        nc_files = [target_path]
    else:
        # Ricerca ricorsiva di Markers.00000.nc nelle sottocartelle
        nc_files = sorted(glob.glob(os.path.join(target_path, "**/Markers.00000.nc"), recursive=True))
        if not nc_files:
            nc_files = sorted(glob.glob(os.path.join(target_path, "*.nc")))

    print(f"📁 Cartella di ricerca: {target_path}")
    print(f"✅ Trovati {len(nc_files)} file NetCDF. Inizio elaborazione...\n")
    results = []
    for filepath in nc_files:
        try:
            m = evaluate_pressure_metrics(filepath)
            results.append(m)
            # Mostra il percorso relativo per leggibilità
            rel_path = os.path.relpath(filepath, target_path)
            print(f"  [OK] {rel_path}")
            print(f"       → RMS={m['rms_error']:.3f}, P_max={m['p_max_num']:.3f} Pa, Overshoot={m['overshoot_abs']:.3f}")
        except Exception as e:
            print(f"  [ERR] Impossibile elaborare {filepath}: {e}")

    if results:
        generate_benchmark_summary(results, OUTPUT_TXT)
        generate_plot_data(results, OUTPUT_CSV)

if __name__ == '__main__':
    main()
