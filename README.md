# Teoría Estructural del Sudoku mediante Grillas ($4\times 4$, $9\times 9$, $16\times 16$ y $25\times 25$)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24898474.svg)](https://doi.org/10.5281/zenodo.24898474)
[![Portal Interactivo](https://img.shields.io/badge/Portal_Web_3D%2F4D-GitHub_Pages-38bdf8)](https://miguelquinteiro.github.io/Teoria-Estructural-Sudoku-Grillas/)
[![YouTube](https://img.shields.io/badge/Video_Divulgativo-YouTube_6_min-ef4444)](https://youtu.be/GNo_ex2OfgI)
[![Flickr](https://img.shields.io/badge/Galer%C3%ADa_Arte_Matem%C3%A1tico-Flickr_147_obras-a78bfa)](https://www.flickr.com/photos/160460775@N03/)
[![Instagram](https://img.shields.io/badge/Instagram-%40miguel.quinteiro-ec4899)](https://www.instagram.com/miguel.quinteiro/)
[![Cafecito](https://img.shields.io/badge/Apoyar_Investigaci%C3%B3n-Cafecito_AR-f5b942)](https://cafecito.app/miguelquinteiro)
[![Ko-fi](https://img.shields.io/badge/Support_Research-Ko--fi_%2F_PayPal-38bdf8)](https://ko-fi.com/miguelquinteiro)

**15 años de investigación independiente** (colaboración Humano–IA) sobre la arquitectura algebraica, geométrica, combinatoria y espectral del Sudoku formulada sobre el cristal de **Grillas** $\mathcal{T}_b \cong (S_b)^{2b}$.

- **Autores:** Miguel Ángel Quinteiro Fernández · Miguel Ángel Quinteiro Piñero
- **Colaboración IA:** *Nexus-Prime* · *Google Antigravity* · *Minerva (ChatGPT — Auditoría Adversarial Independiente)*
- **DOI oficial (Zenodo / CERN):** https://doi.org/10.5281/zenodo.24898474 *(todas las versiones: https://doi.org/10.5281/zenodo.24898473)*
- **Portal Web Interactivo (3D/4D + PDFs):** https://miguelquinteiro.github.io/Teoria-Estructural-Sudoku-Grillas/
- **Video divulgativo (YouTube, 6 min):** https://youtu.be/GNo_ex2OfgI
- **Galería de Arte Matemático (Flickr · 147 obras):** https://www.flickr.com/photos/160460775@N03/
- **Instagram:** https://www.instagram.com/miguel.quinteiro/
- **Apoyar la investigación:** 🇦🇷 [Cafecito (Mercado Pago AR)](https://cafecito.app/miguelquinteiro) · 🌍 [Ko-fi (PayPal USD)](https://ko-fi.com/miguelquinteiro)
- **Versión consolidada:** `v2.0.4` (diciembre de 2026)

---

## Visualizadores Interactivos (WebGL / HTML5, 100% en navegador)

| Explorador | Archivo | Qué permite explorar |
|---|---|---|
| **Portal Principal** | `index.html` | Entrada unificada a toda la biblioteca, visualizadores y auditoría |
| **Teseracto $4\times 4$ (4D)** | `teseracto_4x4_topologia.html` | Las $24$ caras cuadradas de $Q_4$ ($12$ Modelos en $3\times 4$ paralelas + $12$ agujeros), bisagras, nodos Gephi y $\chi=-4$ |
| **Explorador 3D $9\times 9$ ($46{.}656$ Grillas)** | `explorador_46656_3d.html` | 4 pasos guiados en WebGL2: $5{.}184$ placas $3\times 3$ paralelas de Familia Uno, bisagras Nivel 2, los $16$ niveles en Grilla 1 y nube completa ($17{.}972$ vecinas) |
| **Curvas y Espectro Hecke ($8$ vistas)** | `curvas_parametros_sudoku.html` | Escalado $b=2\dots 5$, escalera $K_1\dots K_9$, $28$ módulos de Specht en $16\times 16$, rango Tucker y Eckart–Young |
| **Reporte Maestro Interactivo** | `resultado.html` | Síntesis interactiva completa de la investigación (`4×4`, `9×9`, `16×16`, red neuronal en vivo) |

---

## Biblioteca Científica (PDFs verificados)

| Documento | Archivo | Versión | Págs. |
|---|---|---|---:|
| **Monografía Unificada** | `PDF/Monografia_Teoria_Estructural_Sudoku_Grillas.pdf` | `v2.0.4` | 34 |
| **Glosario Matemático–Computacional** | `PDF/Glosario_Matematico_Computacional_Sudoku.pdf` | `v1.0.1` | 9 |
| **Nota Técnica 1** — *Invariancia de Escala y Cuantización Orbital* | `PDF/Invariancia_de_Escala_Cuantizacion_Orbital_Sudoku_v2.pdf` | `v2.1` | 7 |
| **Nota Técnica 2 (ES)** — *Fórmula Positiva Dual $9\times 9$* | `PDF/Formula_Positiva_Dual_Sudoku_9x9.pdf` | `v3.1` | 7 |
| **Nota Técnica 2 (EN)** — *Positive Dual Formula $9\times 9$* | `PDF/Positive_Dual_Formula_Sudoku_9x9_EN.pdf` | `v3.1` | 7 |
| **Nota Técnica 3** — *Puente Algebraico Órbitas ↔ Tensores* | `PDF/Puente_Algebraico_Orbitas_Tensores_Sudoku.pdf` | `v1.1` | 6 |
| **Nota Técnica 4** — *Frontera Espectral Hecke $16\times 16$* | `PDF/Frontera_Espectral_Hecke_Sudoku_16x16.pdf` | `v1.2` | 7 |

---

## Resultados Principales Certificados

- **$4\times 4$ ($b=2$):** $16$ Grillas ($Q_4$), $12$ Modelos ($24 - 12$ caras agujero), $D(2)=7$, $\chi(\Delta(\mathcal{G}_2))=-4$, Betti $(1,5,0,0)$, politopo + Farkas exacto y red equivariante `G3_v4` con **$0 / 786{.}432$ errores**.
- **$9\times 9$ ($b=3$):** $46{.}656$ Grillas, Semilla $\mathrm{Sem}(3)=5{.}184$, partición exacta de los $16$ niveles ($5{.}472{.}730{.}538$ familias, $18{.}383{.}222{.}420{.}692{.}992$ modelos sin redondeo), $161$ órbitas de Anti-Grillas $A_{18}$ ($C_5/C_7/C_9$), testigo $A_{27}$ y **Fórmula Positiva Dual en `uint128`** que reproduce $S(3) = 6{.}670{.}903{.}752{.}021{.}072{.}936{.}960$ desde cero en **$8{,}17\;\text{s}$** sin backtracking ni signos negativos. Característica de Euler exacta: $\chi(\Delta(\mathcal{G}_3)) = +329{.}238{.}041{.}725{.}126{.}080 = 5{.}184 \times 63{.}510{.}424{.}715{.}495$.
- **$16\times 16$ ($b=4$):** $D(4) = 41{.}685{.}061{.}617$, $\mathrm{Sem}(4) = 6{.}879{.}707{.}136$ (cierre algebraico de los $16$ escalones), $|\mathcal{P}_{16}^{(4)}| = 2{.}627{.}625$, **$198$ órbitas canónicas** de $R_{16}$, pletismo $s_4[s_4]$ ($28$ módulos de Specht), álgebra de Hecke no conmutativa $\mathcal{H}_4 \cong \mathbb{C}^{23} \oplus M_2(\mathbb{C})^5$ ($\dim 43$), **rango Tucker completo** de $R_{16}$ por Gershgorin ($3{.}114{,}3\times$) y suma parcial exacta de subgrafos en $K_{4,4}$ de grado $\le 2$: **$5{,}962800240 \times 10^{98}$** ($+0{,}074135\%$ sobre campo medio, sin parámetros libres).

---

## Reproducibilidad y Auditoría (`CODIGO_AUDITORIA/`)

Desde la raíz del repositorio, verifica las sumas SHA-256 y ejecuta las auditorías:

```bash
(cd CODIGO_AUDITORIA && sha256sum -c SHA256SUMS.txt)

# 1. Escalera exacta K1..K9 = S(3) en ~8 s (C++17)
g++ -O3 -std=c++17 CODIGO_AUDITORIA/mat04_v3_uint128_exact.cpp -o mat04_exact && ./mat04_exact

# 2. Auditoría exacta del Puente Algebraico (MIS-001..003)
python CODIGO_AUDITORIA/auditoria_puente_mis001_003.py

# 3. Álgebra de Hecke H4 exacta (43^3 constantes) + auditoría espectral 16x16 (ESP-01..05)
mkdir -p build/auditoria
g++ -O3 -std=c++17 CODIGO_AUDITORIA/hecke_exact_16x16.cpp -o build/auditoria/hecke16
build/auditoria/hecke16 build/auditoria/hecke_16x16_exact_data.json
python CODIGO_AUDITORIA/auditoria_espectral_16x16.py \
  --data build/auditoria/hecke_16x16_exact_data.json \
  --export-csv build/auditoria/catalogo_198_orbitas_R16.csv
cmp CODIGO_AUDITORIA/catalogo_198_orbitas_R16.csv build/auditoria/catalogo_198_orbitas_R16.csv
```

---

## Licencia y Cita

- Código fuente y visualizadores: **MIT License**.
- Monografía, Notas Técnicas, Glosario y catálogos: **CC BY 4.0**.
- Consulta `CITATION.cff` para citación automática (GitHub / Zenodo DOI).
