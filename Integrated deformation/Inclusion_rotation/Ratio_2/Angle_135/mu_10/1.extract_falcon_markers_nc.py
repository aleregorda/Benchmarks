#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
===============================================================================
SCRIPT PER ESTRAZIONE E ANALISI CORRETTA MARCATORI NETCDF (FALCON) - v2
===============================================================================
Questo script legge tutti i file NetCDF ('Markers.*.nc') del solutore FALCON,
estrae i marcatori appartenenti alle strutture/clasti (es. tipi 10)
ed esegue il post-processing avanzato con le seguenti correzioni:

1. MEDIA CIRCOLARE (Circular Mean):
   Utilizza atan2(mean(sin), mean(cos)) con periodo 180° per la mediazione di
   angoli direzionali (theta, theta_p) su marcatori multipli. Evita gli errori
   di discontinuità a ±90° (che producevano mediations errate a 0°).

2. TENSORE DI COVARIANZA SPAZIALE (theta_R):
   Calcola l'inclinazione dell'asse maggiore del clasto (theta_R) dalla matrice
   di covarianza delle coordinate (X_marc, Y_marc) di tutti i marcatori target.

3. COMPONENTI PLASTICHE PURE:
   Estrae e1pt e e2pt per le deformazioni plastiche principali (eps1, eps2).

4. SROTOLAMENTO CORRETTO (UNWRAPPING - Colonna 9 e 10):
   Applica il corretto srotolamento continuo dell'angolo (periodo 180°) sulle
   serie temporali di theta e theta_R, eliminando i salti artificiali a 180°.

5. CALCOLO COMPLETO DELLE 17 COLONNE FORMATO DATA.TXT:
   Genera sia il file a 8 colonne base, sia il file completo a 17 colonne con
   i parametri analitici di Jeffery (1922) / Schmid & Podladchikov (2003).
===============================================================================
"""

import os
import sys
import glob
import re
import numpy as np
import pandas as pd

try:
    from netCDF4 import Dataset
except ImportError:
    print("ERRORE: La libreria 'netCDF4' non è installata. Installala con: pip install netCDF4")
    sys.exit(1)


def circ_mean_deg(angles_deg, period=180.0):
    """
    Calcola la media circolare per angoli espressi in gradi con simmetria 'period'.
    Evita il problema della media aritmetica vicino alla discontinuità del wrapping.
    """
    if len(angles_deg) == 0:
        return 0.0
    angles_rad = np.radians(angles_deg * (360.0 / period))
    sin_mean = np.mean(np.sin(angles_rad))
    cos_mean = np.mean(np.cos(angles_rad))
    mean_rad = np.arctan2(sin_mean, cos_mean)
    mean_deg = np.degrees(mean_rad) * (period / 360.0)
    return mean_deg


def unwrap_deg(angles_deg, period=180.0):
    """
    Srotola (unwrap) una serie temporale di angoli in gradi mantenendo la continuità.
    """
    rad = np.radians(angles_deg * (360.0 / period))
    unwrapped_rad = np.unwrap(rad)
    return np.degrees(unwrapped_rad) * (period / 360.0)


def analizza_file_nc(filepath, target_types, target_types_geom):
    """
    Legge un singolo file NetCDF ed esegue l'estrazione tensoriale e statistica.
    """
    with Dataset(filepath, 'r') as nc:
        # 1. Estrarre il tempo di simulazione
        time_val = 0.0
        for attr_name in nc.ncattrs():
            if 'time' in attr_name.lower():
                time_val = float(nc.getncattr(attr_name))
                break

        # 2. Lettura variabili marcatori
        types = nc.variables['type'][:]
        x = nc.variables['X_marc'][:]
        y = nc.variables['Y_marc'][:]

        theta_var = nc.variables['theta_p'][:] if 'theta_p' in nc.variables else np.zeros_like(x)
        theta_p_var = nc.variables['theta'][:] if 'theta' in nc.variables else np.zeros_like(x)
        theta_r_p_var = nc.variables['theta_r_p'][:] if 'theta_r_p' in nc.variables else None

        # Componenti plastiche pure
        e1pt = nc.variables['e1pt'][:] if 'e1pt' in nc.variables else np.zeros_like(x)
        e2pt = nc.variables['e2pt'][:] if 'e2pt' in nc.variables else np.zeros_like(x)

        e2t = nc.variables['e2t'][:] if 'e2t' in nc.variables else np.zeros_like(x)
        spin = nc.variables['spin'][:] if 'spin' in nc.variables else np.zeros_like(x)

        press = nc.variables['Press'][:] if 'Press' in nc.variables else np.zeros_like(x)

        # 3. Maschera marcatori selezionati
        mask = np.isin(types, target_types)
        nc_count = np.sum(mask)
        mask2 = np.isin(types, target_types_geom)

        if nc_count == 0:
            return None

        # 1. Estrarre X e Y per i marcatori selezionati
        xc = x[mask2]
        yc = y[mask2]
        # 2. Centroide e coordinate relative 
        dx = xc - np.mean(xc)
        dy = yc - np.mean(yc)
        # 3. Covarianze
        Cxx = np.mean(dx**2)
        Cyy = np.mean(dy**2)
        Cxy = np.mean(dx * dy)
        # 4. Autovalori della matrice 2D
        cov_matrix = np.array([[Cxx, Cxy], [Cxy, Cyy]])
        evals = np.linalg.eigvalsh(cov_matrix)
        # 5. Rapporto d'aspetto geometrico reale a/b
        val_min, val_max = max(1e-15, evals[0]), max(1e-15, evals[1])
        rc_eff = np.sqrt(val_max / val_min)

        # 4. Inclinazione geometrica del clasto via Tensore di Covarianza 2D (theta_R)
        theta_R_deg = circ_mean_deg(theta_r_p_var[mask], period=180.0)

        # 5. Medie circolari per gli angoli direzionali
        theta_mean = circ_mean_deg(theta_var[mask], period=180.0)
        theta_P_mean = circ_mean_deg(theta_p_var[mask], period=180.0)

        # 6. Medie aritmetiche per le deformazioni e cinematica
        eps1_mean = np.mean(e1pt[mask])
        eps2_mean = np.mean(e2pt[mask])

        strain_mean = np.mean(e2t[mask])
        spin_mean = np.mean(spin[mask])
        press_mean = np.mean(press[mask])

        return {
            'time': time_val,
            'theta': theta_mean,
            'theta_R': theta_R_deg,
            'theta_P': theta_P_mean,
            'eps1': eps1_mean,
            'eps2': eps2_mean,
            'strain': strain_mean,
            'spin': spin_mean,
            'rc_eff': rc_eff,
            'n_markers': nc_count,
            'press': press_mean
        }

def processa_cartella(input_dir, output_filename, target_types, target_types_geom, r_c, gamma_dot_nominal, theta_iniziale):
    """
    Processa l'intera serie temporale NetCDF e genera i file di output corretti.
    """
    print("=" * 70)
    print(" FALCON NetCDF Marker Extractor & Post-Processing (v2)")
    print("=" * 70)
    print(f"Cartella input: {os.path.abspath(input_dir)}")
    print(f"Tipi marcatori utilizzati: {target_types}")
    print(f"File output:    {output_filename}")
    print(f"Rapporto aspetto clasto: {r_c}")
    print(f"Velocità di taglio nominale: {gamma_dot_nominal}")
    print(f"Angolo iniziale del clasto: {theta_iniziale}°")
    print("=" * 70)

    search_pattern = os.path.join(input_dir, "Markers.*.nc")
    files = glob.glob(search_pattern)
    if not files:
        files = glob.glob(os.path.join(input_dir, "*.nc"))

    if not files:
        print(f"ERRORE: Nessun file NetCDF (*.nc) trovato in '{input_dir}'.")
        return False

    def estrai_numero_step(fpath):
        nums = re.findall(r'\d+', os.path.basename(fpath))
        return int(nums[-1]) if nums else 0

    files = sorted(files, key=estrai_numero_step)
    print(f"Trovati {len(files)} file NetCDF. Inizio elaborazione...")

    results = []
    for idx, fpath in enumerate(files):
        fname = os.path.basename(fpath)
        res = analizza_file_nc(fpath, target_types=target_types, target_types_geom=target_types_geom)
        if res is not None:
            results.append(res)
            if idx % 10 == 0 or idx == len(files) - 1:
                print(f"  [{idx+1}/{len(files)}] {fname} -> t={res['time']:.4f}, theta_R={res['theta_R']:.2f}°, spin={res['spin']:.4f}")

    if not results:
        print("ERRORE: Nessun marcatore estratto dai file.")
        return False

    df = pd.DataFrame(results)

    # Se 'time' è nullo o costante, crea una sequenza temporale fittizia
    if df['time'].max() == df['time'].min():
        print("NOTA: L'attributo tempo è fisso o nullo nei file, generato indice temporale sequenziale.")
        df['time'] = np.arange(len(df)) * 0.01

    # -------------------------------------------------------------------------
    # CALCOLO DELLE COLONNE DERIVATE E SROTOLAMENTO CORRETTO (UNWRAPPING)
    # -------------------------------------------------------------------------
    t = df['time'].values
    theta_raw = df['theta'].values
    theta_r_raw = df['theta_R'].values

    # Colonna 9 & 10: Srotolamento continuo degli angoli (periodo 180°)
    df['theta_unwrapped'] = unwrap_deg(theta_raw, period=180.0)
    df['theta_r_unwrapped'] = unwrap_deg(theta_r_raw, period=180.0)

    # Colonna 11: theta_ang per cinematica della matrice
    df['theta_ang'] = df['spin'] - df['strain'] * np.sin(
        np.deg2rad(2 * (df['theta_r_unwrapped'].shift(1).fillna(df['theta_r_unwrapped'].iloc[0]) - df['theta_P']))
    )

    # Colonna 12, 13, 14: R, r, wk
    df['R'] = np.exp(df['eps1'] - df['eps2'])
    df['r'] = np.abs(df['spin']) / np.where(df['strain'] == 0, 1e-15, df['strain'])
    df['wk'] = np.abs(df['spin']) / np.sqrt(df['spin']**2 + df['strain']**2 + 1e-15)

    # -------------------------------------------------------------------------
    # SOLUZIONE ANALITICA TEORICA DI JEFFERY (1922) / SCHMID & PODLADCHIKOV (2003)
    # -------------------------------------------------------------------------

    B = (r_c**2 - 1.0) / (r_c**2 + 1.0)  # Fattore di Bretherton (0.60 per r_c=2.0)

    theta_r0_rad = np.radians(theta_iniziale)

    t_rel = t - t[0]
    phi0 = np.arctan(r_c * np.tan(theta_r0_rad))
    arg = -(gamma_dot_nominal * t_rel) / (r_c + 1.0 / r_c) + phi0
    theta_ana = np.degrees(np.arctan((1.0 / r_c) * np.tan(arg)))

    # Colonna 15: Velocità angolare analitica PURA (rad/s)
    theta_ana_rad_arr = np.radians(theta_ana)
    theta_dot_ana_pure = -0.5 * gamma_dot_nominal * (1.0 - B * np.cos(2.0 * theta_ana_rad_arr))
    df['theta_dot_ana'] = theta_dot_ana_pure

    # Colonna 16: Angolo analitico continuo di Jeffery
    df['theta_ana_wrapped'] = ((theta_ana - theta_iniziale + 90.0) % 180.0) - 90.0

    # Colonna 17: theta_r_fittizio (clasto ruotato di X° all'inizio)
    theta_shift = df['theta_R']
    df['theta_r_fittizio'] = ((theta_shift + 90.0) % 180.0) - 90.0

    # -------------------------------------------------------------------------
    # SALVATAGGIO DEI FILE DI OUTPUT
    # -------------------------------------------------------------------------
    df[['time', 'theta', 'theta_R', 'theta_P', 'eps1', 'eps2', 'strain', 'spin', 'theta_unwrapped', 'theta_r_unwrapped',
        'theta_ang', 'R', 'r', 'wk', 'theta_dot_ana', 'theta_ana_wrapped', 'theta_r_fittizio', 'rc_eff','press']].to_csv(
        output_filename,
        index=False,
        float_format='%.6f')

    print("-" * 70)
    print(f"✅ Estratto dataset completo ({len(df)} righe)!")
    print(f"📄 Salvato in: {os.path.abspath(output_filename)}")

def main():
    # =========================================================================
    # IMPOSTA QUI I TUOI PERCORSI E PARAMETRI PREDEFINITI
    # =========================================================================
    input_dir = "FALCON/output_18/Solution/Markers_nc"
    output_filename = "extracted_parameters.csv"
    target_types = (10)             # Tipi di marcatori da estrarre
    target_types_geom = (6, 7, 8, 9)        # Tipi di marcatori per calcolo geometrico (rc_eff)
    theta_iniziale = 135.0            # Angolo iniziale fittizio per theta_r_fittizio
    r_c = 2.0                       # Rapporto di aspetto del clasto (r_c)
    gamma_dot_nominal = 1.0         # Velocità di taglio nominale

    # =========================================================================

    processa_cartella(input_dir, output_filename, target_types, target_types_geom, r_c, gamma_dot_nominal, theta_iniziale)


if __name__ == '__main__':
    main()
