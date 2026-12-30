# -*- coding: utf-8 -*-
"""09_imagery_table.py — Tabla S1: disponibilidad de imágenes submétricas (≤ 1 m) en el área de
estudio por quinquenio y sensor. Fuente: Imagery availability/tabla_cobertura_quinquenios.csv
(generada por Imagery availability/05_coverage_table.py).
La Figura S2 la genera Imagery availability/06_sensor_breakdown.py."""
import os, pandas as pd
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
t = pd.read_csv(os.path.join(B, "Imagery availability", "tabla_cobertura_quinquenios.csv"))
t = t.rename(columns={"Periodo": "Period", "Escenas": "Scenes", "Cobertura del periodo (%)": "Period coverage (%)",
                      "Cobertura acumulada (%)": "Cumulative coverage (%)"})
t["Period"] = t["Period"].str.replace("presente", "present")
t.to_csv(os.path.join(B, "tables", "supplementary", "Table_S1_imagery_coverage.csv"), index=False)
print(t.to_string())
