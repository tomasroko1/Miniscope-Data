# Miniscope-Data

Procesamiento y generación de mapas de actividad espacial en CA1.

---

## Estructura del repositorio

```text
├── core/
│   ├── caliali_loader.py                # Carga de trazas CaliAli (S, C_raw, C) desde HDF5/MATLAB
│   ├── data_loader.py                   # Carga de tracking (x, y, t) y metadatos de DataBase
│   └── place_fields.py                  # Estimador gaussiano continuo de rate maps
├── run_batch.py                         # Script principal de procesamiento y generación de figuras
├── run_caliali_batch.sh                 # Wrapper para ejecutar en el servidor/clúster
└── requirements.txt                     # Dependencias mínimas de Python
```

---

## Instalación

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

---

## Uso

El batch del clúster lee posición de DeepLabCut, tiempo y calcio del mismo `*_merged.mat` en `/mnt/NAS/Miniscopes/Reg_CA1/DataBase/<animal>/`. Está habilitado para R004, R005 y R006. Los archivos actualizados contienen `act.S` y `act.C`, y el batch usa los cuadros tal como están en el merged.

### 1. Ejecución mediante el script en el cluster

El script `./run_caliali_batch.sh` detecta automáticamente el entorno de Python y organiza las salidas en `results/`:

```bash
# Correr todo el lote completo con señal S (actividad deconvolucionada)
./run_caliali_batch.sh

# Correr el lote con la traza de calcio denoised (C)
./run_caliali_batch.sh --signal C

# Correr solo un animal y una sesión específica (ej. para probar)
./run_caliali_batch.sh --signal C --animal R006 --session 2026_06_16_merged.mat

# Asignar un nombre/sufijo personalizado a la carpeta de salida
./run_caliali_batch.sh --signal S --run-name nueva_version

# Forzar la regeneración y sobrescribir mapas si el .mat cambió
./run_caliali_batch.sh --signal S --animal R005 --session 2026_06_18_merged.mat --overwrite
```

### 2. Ejecución directa con python

```bash
python run_batch.py \
    --data-dir /mnt/NAS/Miniscopes/Reg_CA1/DataBase \
    --merged-input \
    --signal S \
    --animal R005 \
    --session 2026_06_18_merged.mat
```
