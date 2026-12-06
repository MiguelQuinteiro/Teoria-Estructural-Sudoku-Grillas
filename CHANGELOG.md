# CHANGELOG — Proyecto de Investigación Estructural del Sudoku

Registro maestro unificado de versiones, misiones matemáticas, conjeturas resueltas, correcciones aplicadas y fronteras abiertas en todos los documentos del proyecto.

---

## Inventario de Documentos Vigentes (2026-12-05)

| Documento | Archivo PDF | Versión vigente | Págs. | Estado |
|---|---|---|---:|---|
| **Monografía Unificada** | `PDF/Monografia_Teoria_Estructural_Sudoku_Grillas.pdf` | **v2.0.4** (Tabla 3.1 completa + grados exactos $D(2)=7$, $D(4)$, $D(5)$) | 34 | Consolidada |
| **Nota Técnica 1** — *Invariancia de Escala y Cuantización Orbital* | `PDF/Invariancia_de_Escala_Cuantizacion_Orbital_Sudoku_v2.pdf` | **v2.1** | 7 | Sincronizada con Puente v1.1 y Espectral v1.2 |
| **Nota Técnica 2 (ES)** — *Fórmula Positiva Dual `9×9`* | `PDF/Formula_Positiva_Dual_Sudoku_9x9.pdf` | **v3.1** (errata `2.627.625` subsanada) | 7 | Publicada y verificada |
| **Nota Técnica 2 (EN)** — *Positive Dual Formula `9×9`* | `PDF/Positive_Dual_Formula_Sudoku_9x9_EN.pdf` | **v3.1** (errata `2.627.625` subsanada) | 7 | Publicada y sincronizada con ES |
| **Nota Técnica 3** — *Puente Algebraico Órbitas ↔ Tensores* | `PDF/Puente_Algebraico_Orbitas_Tensores_Sudoku.pdf` | **v1.1** (errata `2.627.625` subsanada) | 6 | Blindada (`MIS-001`–`MIS-003`) |
| **Nota Técnica 4** — *Frontera Espectral `16×16` ($\mathcal{H}_4$, $s_4[s_4]$)* | `PDF/Frontera_Espectral_Hecke_Sudoku_16x16.pdf` | **v1.2** | 7 | Depurada (`MIS-004`–`MIS-007`) |
| **Glosario Didáctico** — *Glosario Matemático–Computacional* | `PDF/Glosario_Matematico_Computacional_Sudoku.pdf` | **v1.0.1** (grados exactos $D(2)=7$, $D(4)=41.685.061.617$) | 9 | Guía para computistas (`7` bloques) |

---

## Historial Cronológico por Misión

### `2026-12-05` · `AUD-04 / MONO-v2` — Depuración Cruzada de Auditoría, Paquete Reproducible y Monografía `v2.0`
- **Documentos afectados:** `Frontera Espectral` (`v1.1 → v1.2`), `Invariancia` (`v2 → v2.1`), `CODIGO_AUDITORIA/` (`MANIFEST.json`, `SHA256SUMS.txt`), `CHANGELOG.md`, `Monografia` (`v1 → v2.0`).
- **Correcciones incorporadas (Auditoría Adversarial Cruzada de *Minerva / ChatGPT*):**
  1. Unificación exacta de la contribución parcial de todos los subgrafos de grado $\le 2$ en `16×16`: **`5,962800240 × 10⁹⁸`** (`+0,07413458%` sobre $S_{\mathrm{MF}}(4)$, incluyendo `18` pares disjuntos $C_4\sqcup C_4$, $+0,00000076\%$, frente a `5,962800194 × 10⁹⁸` sin $C_4\sqcup C_4$), aclarando que no constituye el entero exacto abierto $S(4)$.
  2. Nota explícita de normalización en Tabla 4 (`9×9`): contribuciones de subgrafos normalizadas respecto de $S_{\mathrm{MF}}(3)$ vs. columna de error relativo normalizada respecto de $S(3)$.
  3. Rediseño limpio en 3 niveles de la Figura 1 de `Frontera Espectral v1.2`.
  4. Cota cuantitativa de **Eckart–Young** en el Teorema 5.1 (`99%` del rango $\implies$ error relativo Frobenius $\ge 10,00\%$).
  5. Actualización de Conjetura 5.1 en `Invariancia v2.1`: 5.1(1) restringida a $b\ge 5$ (cerrado $b=4$ en `Puente v1.1`); 5.1(3) dividida en puente general + 2 órbitas de $R_9$ (demostrados) vs. $S(4)$ exacto (abierto).
  6. Publicación de `CODIGO_AUDITORIA/MANIFEST.json` y `CODIGO_AUDITORIA/SHA256SUMS.txt` con comandos exactos de compilación y verificación.
  7. Consolidación de la **Monografía `v2.0` Completa** (Parte I: Caps. 1–6 originales; Parte II: Caps. 7–10 con `MAT-01`–`MAT-06`; Cap. 11: Síntesis, Problemas Abiertos y Trazabilidad).

### `2026-12-05` · `MAT-06 / AUD-03` — Frontera Espectral `16×16` y Cierre `MIS-004`–`MIS-007`
- **Documentos afectados:** `Frontera Espectral` (`v1.0 → v1.1`), `FPD v3.1` (ES/EN), `Puente v1.1`, `CODIGO_AUDITORIA/`.
- **Resultados incorporados:**
  - Corrección de errata en `FPD v3.1` y `Puente v1.1`: $|\mathcal{P}_{16}^{(4)}| = |\mathcal{P}_{15}^{(4)}| = 2{.}627{.}625$ (en lugar de `63.063.000`).
  - Clasificación exacta de `198` órbitas de $R_{16}$ (`38.550` vectores $\to 201 \to 198$ por `3` fusiones), catálogo `catalogo_198_orbitas_R16.csv` (`MIS-004`).
  - Pletismo exacto $s_4[s_4]$ (`28` módulos de Specht: `23` con $m=1$, `5` con $m=2$), `79.507` constantes de estructura exactas de $\mathcal{H}_4\cong\mathbb{C}^{23}\oplus M_2(\mathbb{C})^5$ (`hecke_exact_16x16.cpp`), $3$ pares cuadráticos irracionales, ruptura no conmutativa $[L_M,L_B]\neq 0$ con ángulos propios $\theta_\lambda \le 42,47^\circ$ (`MIS-005`).
  - Autovalor exacto $\lambda_{V_2}(M_\perp^{(b)}) = -(b!)^{b-1}/b$ y Teorema de Expansión de Subgrafos sobre $K_{b,b}$ (`MIS-006`).
  - Prueba por Gershgorin ($3{.}114\times$ dominancia diagonal de $G_R^{(4)}\in\mathcal{H}_4$) de rango Tucker completo `2.627.625 / 2.627.625` en los 4 modos de $R_{16}$ (`MIS-007`).

### `2026-12-05` · `MAT-05 / AUD-02` — Blindaje `Invariancia v2` y `Puente Algebraico v1.1` (`MIS-001`–`MIS-003`)
- **Conjeturas resueltas:**
  - Cuantización universal de `Sem(4) = 6.879.707.136` en los `16` escalones de `16×16` (Conjetura 5.1(1) para $b=4$).
  - Núcleo exacto $\ker(\overline{\rho}_k)=H_b$ ($b\ge 2, k\ge 2$), descuantización término a término y cuantización fibra por fibra por $Q_k(b)$.
  - Demostración puramente algebraica (matriz $X(t)$, estabilizadores `7.776` y `144`) del colapso de $R_9$ a `2` órbitas de $S_3\times S_9$.
  - Script reproducible `CODIGO_AUDITORIA/auditoria_puente_mis001_003.py` (`100% PASS`).

### `2026-12-04` · `MAT-04 / AUD-01` — Fórmula Positiva Dual `v3.1` (`ES` + `EN`)
- **Resultados incorporados:** Cierre exacto de la escalera $K_1(3)\dots K_9(3)=S(3)=6{.}670{.}903{.}752{.}021{.}072{.}936{.}960$ en `uint128` portable sin CRT (`mat04_v3_uint128_exact.cpp`), corroboración insesgada Knuth (`mat04_v3_knuth_independent.cpp`) y matriz de verificación independiente.

### `2026-12-01` a `2026-12-04` · `M-01`–`M-06` y `MAT-01`–`MAT-03` — Ciclo 1 (Papers 1–5 y Monografía v1)
- **Resultados incorporados:** Shidoku `4×4` exacto, `46.656` Grillas `9×9`, célula unitaria `5.184`, Politopo de `90` ecuaciones + Farkas, taxonomía exacta de `161` órbitas de Anti-Grillas `A18` + `B27`/`A27`, `GNN-Anti v2` (`4/5` récords mundiales `0`-BT), y escalera $K_3(2..5)$ hasta `25×25` (62 dígitos).

---

## Fronteras Todavía Abiertas
1. **Entero exacto $S(4)$ (`16×16`):** evaluación de subgrafos de $K_{4,4}$ con vértices de grado $\ge 3$ (cumulantes de 3 y 4 cajas / coeficientes $3j$-$4j$ de $S_{16}$ sobre los `28` módulos de Specht y `5` bloques $M_2(\mathbb{C})$).
2. **Cuantización intermedia y estabilizador máximo para $b \ge 5$** (`25×25` y superiores).
3. **Censo completo de Anti-Grillas de orden `6` ($A_{27}$) y tamaño mínimo de clique maximal** en $\Gamma_{46.656}$ ($k\in\{4,5,6\}$).
