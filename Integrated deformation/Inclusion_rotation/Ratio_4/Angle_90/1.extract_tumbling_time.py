#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
===============================================================================
ESTRAZIONE E CONFRONTO DEL TEMPO DI TUMBLING (JEFFERY 1922 vs FALCON)
===============================================================================
Questo script legge i file CSV di parametri estratti ('extracted_parameters.csv')
nelle sottocartelle, calcola il tempo di tumbling numerico T_num e lo confronta
con la soluzione analitica teorica di Jeffery (1922).

Uso:
  python3 extract_tumbling_time.py [cartella_radice]
===============================================================================
"""

import os
import sys
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import netCDF4 as nc

# ============================================================================
# CONFIGURAZIONE - Modifica qui il nome del file di output
# ============================================================================
OUTPUT_TXT = 'tumbling_table.txt'
OUTPUT_CSV = 'tumbling_results.csv'
# ============================================================================

def compute_analytical_tumbling_period(rc, gamma_dot=1.0, angle_deg=180.0):
    """
    Calcola il periodo di tumbling analitico teorico di Jeffery (1922) per ruotare di angle_deg gradi:
    T = (pi / gamma_dot) * (rc + 1/rc) per 180° (mezza rivoluzione / 1 giro di orientazione)
    """
    factor = (angle_deg / 180.0) * np.pi / gamma_dot
    return factor * (rc + 1.0 / rc)


def extract_numerical_tumbling_time(df, target_angle=-180.0):
    """
    Estrae il tempo esatto in cui theta_r_unwrapped raggiunge target_angle (-180°)
    usando l'interpolazione lineare al sotto-step temporale.
    """
    if 'time' not in df.columns:
        raise KeyError("La colonna 'time' non è presente nel dataframe.")

    # Individua la colonna per theta unwrapped
    if 'theta_r_unwrapped' in df.columns:
        theta_unw = df['theta_r_unwrapped'].values
    elif 'theta_R' in df.columns:
        theta_unw = np.unwrap(df['theta_R'].values, period=180.0)
    else:
        raise KeyError("Nessuna colonna 'theta_r_unwrapped' o 'theta_R' trovata nel CSV.")

    time_arr = df['time'].values

    # Assicura che l'angolo inizi vicino a 0 per misurare la rotazione relativa
    theta_rel = theta_unw - theta_unw[0]

    # Cerca il primo punto in cui la rotazione supera o raggiunge target_angle
    idx = np.where(theta_rel <= target_angle)[0]
    if len(idx) == 0:
        # Prova caso positivo se la rotazione ha segno opposto
        idx = np.where(theta_rel >= abs(target_angle))[0]
        if len(idx) == 0:
            return None

    i = idx[0]
    if i == 0:
        return time_arr[0]

    t1, t2 = time_arr[i - 1], time_arr[i]
    a1, a2 = theta_rel[i - 1], theta_rel[i]

    # Interpolazione lineare precisa
    t_interp = t1 + (target_angle - a1) * (t2 - t1) / (a2 - a1)
    return t_interp


def extract_marker_viscosity_type10(folder_path):
    """
    Estrae la viscosità dei marcatori di tipo 10 dal file Markers.00000.nc
    cercando ricorsivamente nelle sottocartelle a partire dalla cartella padre del CSV.
    """
    # Cerca il file Markers.00000.nc ricorsivamente
    markers_files = glob.glob(os.path.join(folder_path, '**', 'Markers.00000.nc'), recursive=True)
    
    if not markers_files:
        return None
    
    markers_file = markers_files[0]  # Usa il primo file trovato
    
    try:
        ds = nc.Dataset(markers_file, 'r')
        type_data = ds.variables['type'][:]
        visc_data = ds.variables['Visc'][:]
        
        # Estrai viscosità per marcatori di tipo 10
        visc_type10 = visc_data[type_data == 10]
        
        ds.close()
        
        if len(visc_type10) > 0:
            return float(visc_type10[0])  # Usa il primo valore
        else:
            return None
    except Exception as e:
        print(f"       ⚠️  Errore lettura viscosità: {e}")
        return None



def main():
    target_path = sys.argv[1] if len(sys.argv) > 1 else '.'
    target_path = os.path.abspath(target_path)
    
    # Ricerca ricorsiva di extracted_parameters.csv nelle sottocartelle
    csv_files = sorted(glob.glob(os.path.join(target_path, "**/extracted_parameters.csv"), recursive=True))
    
    if not csv_files:
        print(f"❌ Nessun file 'extracted_parameters.csv' trovato in '{target_path}'")
        return
    
    print("=" * 95)
    print(" ANALISI CINEMATICA: TEMPO DI TUMBLING (JEFFERY vs FALCON)")
    print("=" * 95)
    print(f"📁 Cartella di ricerca: {target_path}")
    print(f"✅ Trovati {len(csv_files)} file CSV. Inizio elaborazione...\n")
    
    results = []
    
    for csv_file in csv_files:
        try:
            # Estrai il nome della cartella padre
            folder_name = os.path.basename(os.path.dirname(csv_file))
            folder_path = os.path.dirname(csv_file)
            
            print(f"  [OK] {folder_name}")
            
            df = pd.read_csv(csv_file)
            
            # 2. Estrazione parametri del modello numerico
            t_num_180 = extract_numerical_tumbling_time(df, target_angle=-180.0)
            
            rc_nominal = 4.0
            rc_eff_mean = df['rc_eff'].mean() if 'rc_eff' in df.columns else rc_nominal
            
            t_ana_nom = compute_analytical_tumbling_period(rc_nominal, angle_deg=180.0)
            t_ana_eff = compute_analytical_tumbling_period(rc_eff_mean, angle_deg=180.0)
            
            # Estrai viscosità marcatori tipo 10
            visc_type10 = extract_marker_viscosity_type10(folder_path)
            
            if t_num_180 is not None:
                err_nom = t_num_180 - t_ana_nom
                err_eff = t_num_180 - t_ana_eff
                err_nom_rel = abs(err_nom / t_ana_nom) * 100.0
                err_eff_rel = abs(err_eff / t_ana_eff) * 100.0
                
                results.append({
                    'folder': folder_name,
                    'visc_type10': visc_type10,
                    't_num': t_num_180,
                    't_ana_nom': t_ana_nom,
                    't_ana_eff': t_ana_eff,
                    'rc_eff': rc_eff_mean,
                    'err_nom': err_nom,
                    'err_eff': err_eff,
                    'err_nom_rel': err_nom_rel,
                    'err_eff_rel': err_eff_rel
                })
                
                print(f"       T_num={t_num_180:.4f}s, T_ana_nom={t_ana_nom:.4f}s, T_ana_eff={t_ana_eff:.4f}s")
                print(f"       Err_nom={err_nom:+.4f}s ({err_nom_rel:+.2f}%), Err_eff={err_eff:+.4f}s ({err_eff_rel:+.2f}%)")
                if visc_type10 is not None:
                    print(f"       Visc_type10={visc_type10:.6e}")
            else:
                print(f"       ⚠️  Clasto non ha raggiunto -180°")
                
        except Exception as e:
            print(f"  [ERR] {os.path.basename(os.path.dirname(csv_file))}: {e}")
    
    if results:
        # Ordina i risultati per viscosità crescente
        results.sort(key=lambda x: x['visc_type10'] if x['visc_type10'] is not None else float('inf'))
        generate_summary_table(results, OUTPUT_TXT)
        generate_csv_table(results, OUTPUT_CSV)

def generate_summary_table(results, output_txt):
    """
    Genera una tabella riepilogativa e la salva in un file txt.
    """
    # Definisci le larghezze di ogni colonna (inclusi i separatori)
    col_widths = [32, 14, 16, 16, 10, 14, 13, 14, 12]
    
    # Intestazione
    header_parts = ["Cartella", "T_num (s)", "T_ana_nom (s)", "T_ana_eff (s)", "rc_eff", "Err_nom (s)", "Err_nom (%)", "Err_eff (s)", "Err_eff (%)"]
    table_header = ""
    for i, header in enumerate(header_parts):
        table_header += f"{header:<{col_widths[i]-2}}| " if i < len(header_parts) - 1 else f"{header:<{col_widths[i]}}"
    
    separator = "-" * 150
    
    print("\n" + "=" * 150)
    print(" TABELLA RIEPILOGATIVA")
    print("=" * 150)
    print(table_header)
    print(separator)
    
    table_lines = []
    for row in results:
        line = ""
        values = [
            f"{row['folder']}",
            f"{row['t_num']:.4f}",
            f"{row['t_ana_nom']:.4f}",
            f"{row['t_ana_eff']:.4f}",
            f"{row['rc_eff']:.4f}",
            f"{row['err_nom']:.4f}",
            f"{row['err_nom_rel']:.2f}",
            f"{row['err_eff']:.4f}",
            f"{row['err_eff_rel']:.2f}"
        ]
        for i, val in enumerate(values):
            if i == 0:  # Prima colonna allineata a sinistra
                line += f"{val:<{col_widths[i]-3}}| "
            elif i < len(values) - 1:
                line += f"{val:>{col_widths[i]-3}}| "
            else:
                line += f"{val:>{col_widths[i]}}"
        print(line)
        table_lines.append(line)
    
    print("=" * 150 + "\n")
    
    # Salva in file txt
    with open(output_txt, 'w') as f:
        f.write("=" * 150 + "\n")
        f.write(" TABELLA RIEPILOGATIVA - TEMPO DI TUMBLING\n")
        f.write("=" * 150 + "\n")
        f.write(table_header + "\n")
        f.write(separator + "\n")
        for line in table_lines:
            f.write(line + "\n")
        f.write("=" * 150 + "\n")
    
    print(f"✅ Risultati salvati in: {os.path.abspath(output_txt)}")

def generate_csv_table(results, output_csv):
    """
    Genera un file CSV con i risultati, usando la viscosità tipo 10 come prima colonna.
    """
    df = pd.DataFrame([
        {
            'Visc_type10': row['visc_type10'] if row['visc_type10'] is not None else '',
            'T_num_s': row['t_num'],
            'T_ana_nom_s': row['t_ana_nom'],
            'T_ana_eff_s': row['t_ana_eff'],
            'rc_eff': row['rc_eff'],
            'Err_nom_s': row['err_nom'],
            'Err_nom_percent': row['err_nom_rel'],
            'Err_eff_s': row['err_eff'],
            'Err_eff_percent': row['err_eff_rel']
        }
        for row in results
    ])
    
    df.to_csv(output_csv, index=False)
    print(f"✅ CSV salvato in: {os.path.abspath(output_csv)}")

if __name__ == '__main__':
    main()
