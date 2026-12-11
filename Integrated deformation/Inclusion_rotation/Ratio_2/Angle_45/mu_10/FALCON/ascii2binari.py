#!/usr/bin/env python3
import os
import re
import meshio
import sys


def read_time_myr(vtu_file):
    """Read the simulation time from the VTU root element."""
    with open(vtu_file, "r", encoding="utf-8") as stream:
        header = stream.readline()

    match = re.search(r'\btime_myr="([^"]+)"', header)
    if match is None:
        return None
    return match.group(1)


def write_time_myr(vtu_file, time_myr):
    """Add the simulation time to the root element written by meshio."""
    if time_myr is None:
        return

    with open(vtu_file, "rb") as stream:
        contents = stream.read()

    marker = b"<VTKFile "
    start = contents.find(marker)
    if start < 0:
        raise ValueError("Tag VTKFile non trovato nel file binario")

    end = contents.find(b">", start)
    if end < 0:
        raise ValueError("Intestazione VTK non valida")

    attribute = f' time_myr="{time_myr}"'.encode("ascii")
    contents = contents[:end] + attribute + contents[end:]

    with open(vtu_file, "wb") as stream:
        stream.write(contents)


# ---------------------------------------------------
# File da convertire
# ---------------------------------------------------
if len(sys.argv) != 2:
    print("Uso: ascii2binari.py file.vtu")
    sys.exit(1)

ascii_file = sys.argv[1]

if not os.path.isfile(ascii_file):
    print(f"Errore: file non trovato: {ascii_file}")
    sys.exit(1)

# Output nella stessa cartella
output_dir = os.path.dirname(ascii_file)

# Rimuove "_ascii" dal nome
bin_file = os.path.join(
    output_dir,
    os.path.basename(ascii_file).replace("_ascii", "")
)

# ---------------------------------------------------
# Conversione
# ---------------------------------------------------
print(f"📥 Conversione {ascii_file} → {bin_file}")

time_myr = read_time_myr(ascii_file)

mesh = meshio.read(ascii_file)

meshio.write(
    bin_file,
    mesh,
    file_format="vtu",
    binary=True
)

write_time_myr(bin_file, time_myr)

print(f"✅ {bin_file} creato")

# Cancella ASCII
os.remove(ascii_file)

print(f"🗑️ {ascii_file} eliminato")