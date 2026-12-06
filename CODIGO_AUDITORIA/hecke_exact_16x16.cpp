// ============================================================================
// hecke_exact_16x16.cpp
// Motor C++ autocontenido (C++17, cero dependencias externas) para calcular:
//   (1) Histograma exacto de tipos de ciclo de H * g_perp (|H| = 7,962,624)
//   (2) Las 43x43x43 = 79,507 constantes de estructura racionales exactas
//       del algebra de Hecke H_4 = End_{S_16}(C[P_16^(4)]) sobre denom 7,962,624,
//       con verificacion 100% exacta de balance detallado.
//
// Compilacion:
//   MSVC : cl /O2 /EHsc /std:c++17 hecke_exact_16x16.cpp
//   GCC  : g++ -O3 -std=c++17 hecke_exact_16x16.cpp -o hecke_exact_16x16
// Uso:
//   hecke_exact_16x16 [ruta_salida.json]
// ============================================================================
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

using Mat4 = array<array<uint8_t, 4>, 4>;
using Row4 = array<uint8_t, 4>;

static array<array<int, 4>, 24> S4;

static void init_S4() {
    array<int, 4> p = {0, 1, 2, 3};
    int k = 0;
    do { S4[k++] = p; } while (next_permutation(p.begin(), p.end()));
}

static uint64_t pack_mat(const Mat4& m) {
    uint64_t v = 0;
    int shift = 0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            v |= (uint64_t(m[i][j]) << shift);
            shift += 4;
        }
    return v;
}

static uint64_t canon_mat_packed(const Mat4& m) {
    uint64_t best = UINT64_MAX;
    array<uint16_t, 4> rows;
    for (int cp = 0; cp < 24; ++cp) {
        const auto& c = S4[cp];
        for (int i = 0; i < 4; ++i) {
            rows[i] = uint16_t(m[i][c[0]])
                    | (uint16_t(m[i][c[1]]) << 4)
                    | (uint16_t(m[i][c[2]]) << 8)
                    | (uint16_t(m[i][c[3]]) << 12);
        }
        if (rows[0] > rows[1]) swap(rows[0], rows[1]);
        if (rows[2] > rows[3]) swap(rows[2], rows[3]);
        if (rows[0] > rows[2]) swap(rows[0], rows[2]);
        if (rows[1] > rows[3]) swap(rows[1], rows[3]);
        if (rows[1] > rows[2]) swap(rows[1], rows[2]);
        uint64_t val = uint64_t(rows[0])
                     | (uint64_t(rows[1]) << 16)
                     | (uint64_t(rows[2]) << 32)
                     | (uint64_t(rows[3]) << 48);
        if (val < best) best = val;
    }
    return best;
}

static uint64_t fact(int n) {
    uint64_t r = 1;
    for (int i = 2; i <= n; ++i) r *= i;
    return r;
}

static uint64_t double_coset_size(const Mat4& mat) {
    set<uint64_t> orb;
    for (int rp = 0; rp < 24; ++rp) {
        for (int cp = 0; cp < 24; ++cp) {
            Mat4 nm;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    nm[i][j] = mat[S4[rp][i]][S4[cp][j]];
            orb.insert(pack_mat(nm));
        }
    }
    uint64_t w = 1;
    for (int i = 0; i < 4; ++i) {
        uint64_t d = 1;
        for (int j = 0; j < 4; ++j) d *= fact(mat[i][j]);
        w *= 24 / d;
    }
    return (orb.size() * w) / 24;
}

static map<vector<int>, uint64_t> compute_Hgperp_cycle_types() {
    struct CClass { array<int, 4> sig; uint64_t sz; };
    vector<CClass> classes = {
        {{0, 1, 2, 3}, 1},
        {{1, 0, 2, 3}, 6},
        {{1, 0, 3, 2}, 3},
        {{1, 2, 0, 3}, 8},
        {{1, 2, 3, 0}, 6}
    };
    map<vector<int>, uint64_t> hist;
    for (const auto& cc : classes) {
        const auto& sig = cc.sig;
        uint64_t mult = cc.sz;
        for (int p0 = 0; p0 < 24; ++p0) {
            for (int p1 = 0; p1 < 24; ++p1) {
                for (int p2 = 0; p2 < 24; ++p2) {
                    for (int p3 = 0; p3 < 24; ++p3) {
                        const int* pi[4] = {S4[p0].data(), S4[p1].data(), S4[p2].data(), S4[p3].data()};
                        int perm[16];
                        for (int r = 0; r < 4; ++r)
                            for (int c = 0; c < 4; ++c)
                                perm[4 * r + c] = 4 * sig[c] + pi[c][r];
                        uint16_t vis = 0;
                        vector<int> cyc;
                        cyc.reserve(16);
                        for (int x = 0; x < 16; ++x) {
                            if (vis & (1u << x)) continue;
                            int len = 0, cur = x;
                            while (!(vis & (1u << cur))) {
                                vis |= (1u << cur);
                                cur = perm[cur];
                                ++len;
                            }
                            cyc.push_back(len);
                        }
                        sort(cyc.begin(), cyc.end(), greater<int>());
                        hist[cyc] += mult;
                    }
                }
            }
        }
    }
    uint64_t tot = 0;
    for (const auto& kv : hist) tot += kv.second;
    if (tot != 7962624ULL) {
        cerr << "ERROR: |H| mismatch: " << tot << "\n";
        exit(1);
    }
    return hist;
}

int main(int argc, char** argv) {
    const string out_path = (argc >= 2) ? argv[1] : "hecke_16x16_exact_data.json";
    init_S4();

    cout << "[1/4] Histograma exacto de tipos de ciclo en H * g_perp (|H|=7,962,624)...\n";
    auto hist = compute_Hgperp_cycle_types();
    cout << "      OK: " << hist.size() << " clases de conjugacion distintas.\n";

    cout << "[2/4] Enumerando 43 clases dobles y matrices magicas 4x4 (suma=4)...\n";
    vector<Row4> rows4;
    for (uint8_t a = 0; a <= 4; ++a)
        for (uint8_t b = 0; b <= 4 - a; ++b)
            for (uint8_t c = 0; c <= 4 - a - b; ++c)
                rows4.push_back({a, b, c, uint8_t(4 - a - b - c)});
    map<Row4, int> row_idx;
    for (int i = 0; i < (int)rows4.size(); ++i) row_idx[rows4[i]] = i;

    map<uint64_t, Mat4> dc_map;
    for (int i0 = 0; i0 < (int)rows4.size(); ++i0) {
        for (int i1 = i0; i1 < (int)rows4.size(); ++i1) {
            int c0 = rows4[i0][0] + rows4[i1][0];
            int c1 = rows4[i0][1] + rows4[i1][1];
            int c2 = rows4[i0][2] + rows4[i1][2];
            int c3 = rows4[i0][3] + rows4[i1][3];
            if (c0 > 4 || c1 > 4 || c2 > 4 || c3 > 4) continue;
            for (int i2 = i1; i2 < (int)rows4.size(); ++i2) {
                int d0 = 4 - c0 - rows4[i2][0];
                int d1 = 4 - c1 - rows4[i2][1];
                int d2 = 4 - c2 - rows4[i2][2];
                int d3 = 4 - c3 - rows4[i2][3];
                if (d0 < 0 || d1 < 0 || d2 < 0 || d3 < 0) continue;
                Row4 r3 = {uint8_t(d0), uint8_t(d1), uint8_t(d2), uint8_t(d3)};
                if (r3 < rows4[i2]) continue;
                Mat4 m = {rows4[i0], rows4[i1], rows4[i2], r3};
                uint64_t cp = canon_mat_packed(m);
                if (!dc_map.count(cp)) {
                    Mat4 cm;
                    for (int r = 0; r < 4; ++r)
                        for (int c = 0; c < 4; ++c)
                            cm[r][c] = (cp >> (16 * r + 4 * c)) & 0xF;
                    dc_map[cp] = cm;
                }
            }
        }
    }

    vector<Mat4> dc4;
    vector<uint64_t> dc4_sizes;
    for (const auto& kv : dc_map) {
        dc4.push_back(kv.second);
        dc4_sizes.push_back(double_coset_size(kv.second));
    }
    const int D = (int)dc4.size();
    uint64_t sum_sz = 0;
    for (auto s : dc4_sizes) sum_sz += s;
    if (D != 43 || sum_sz != 2627625ULL) {
        cerr << "ERROR: d=" << D << ", sum=" << sum_sz << "\n";
        return 1;
    }

    unordered_map<uint64_t, int> packed_to_dc;
    for (int d = 0; d < D; ++d) {
        const Mat4& mat = dc4[d];
        for (int rp = 0; rp < 24; ++rp)
            for (int cp = 0; cp < 24; ++cp) {
                Mat4 nm;
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        nm[i][j] = mat[S4[rp][i]][S4[cp][j]];
                packed_to_dc[pack_mat(nm)] = d;
            }
    }
    cout << "      OK: d=" << D << ", |P_16^(4)|=" << sum_sz
         << ", matrices magicas etiquetadas=" << packed_to_dc.size() << "\n";

    vector<int> dc_trans(D);
    for (int d = 0; d < D; ++d) {
        Mat4 tr;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                tr[i][j] = dc4[d][j][i];
        dc_trans[d] = packed_to_dc[pack_mat(tr)];
    }

    cout << "[3/4] Precalculando distribuciones locales 35x35...\n";
    vector<vector<vector<pair<uint64_t, uint32_t>>>> row_dist(
        35, vector<vector<pair<uint64_t, uint32_t>>>(35));
    for (int ic = 0; ic < 35; ++ic) {
        int colors[4], k = 0;
        for (int c = 0; c < 4; ++c)
            for (int t = 0; t < rows4[ic][c]; ++t) colors[k++] = c;
        for (int im = 0; im < 35; ++im) {
            int buckets[4], b = 0;
            for (int j = 0; j < 4; ++j)
                for (int t = 0; t < rows4[im][j]; ++t) buckets[b++] = j;
            unordered_map<uint64_t, uint32_t> mp;
            for (int p = 0; p < 24; ++p) {
                uint64_t dn = 0;
                for (int e = 0; e < 4; ++e)
                    dn += (1ULL << (16 * colors[S4[p][e]] + 4 * buckets[e]));
                mp[dn] += 1;
            }
            for (const auto& kv : mp) row_dist[ic][im].push_back(kv);
        }
    }

    struct RowPerm { array<int, 4> ridx; uint32_t mult; };
    vector<vector<RowPerm>> alpha_rperms(D);
    for (int a = 0; a < D; ++a) {
        array<Row4, 4> cols_a;
        for (int j = 0; j < 4; ++j)
            for (int c = 0; c < 4; ++c)
                cols_a[j][c] = dc4[a][c][j];
        map<array<int, 4>, uint32_t> mp;
        for (int rp = 0; rp < 24; ++rp) {
            array<int, 4> arr;
            for (int i = 0; i < 4; ++i) arr[i] = row_idx[cols_a[S4[rp][i]]];
            mp[arr] += 1;
        }
        for (const auto& kv : mp) alpha_rperms[a].push_back({kv.first, kv.second});
    }

    cout << "[4/4] Calculando 43x43x43 = 79,507 constantes exactas de Hecke...\n";
    vector<vector<vector<uint64_t>>> L_all(
        D, vector<vector<uint64_t>>(D, vector<uint64_t>(D, 0)));
    unordered_map<uint64_t, uint64_t> d01, d23;
    d01.reserve(512);
    d23.reserve(512);

    for (int g = 0; g < D; ++g) {
        array<int, 4> gm;
        for (int i = 0; i < 4; ++i) gm[i] = row_idx[dc4[g][i]];
        for (int a = 0; a < D; ++a) {
            auto& out = L_all[g][a];
            for (const auto& rp : alpha_rperms[a]) {
                const auto& r0 = row_dist[rp.ridx[0]][gm[0]];
                const auto& r1 = row_dist[rp.ridx[1]][gm[1]];
                const auto& r2 = row_dist[rp.ridx[2]][gm[2]];
                const auto& r3 = row_dist[rp.ridx[3]][gm[3]];
                d01.clear();
                for (const auto& x0 : r0)
                    for (const auto& x1 : r1)
                        d01[x0.first + x1.first] += uint64_t(x0.second) * x1.second;
                d23.clear();
                for (const auto& x2 : r2)
                    for (const auto& x3 : r3)
                        d23[x2.first + x3.first] += uint64_t(x2.second) * x3.second;
                uint64_t mult = rp.mult;
                for (const auto& y01 : d01) {
                    uint64_t w01 = mult * y01.second, k01 = y01.first;
                    for (const auto& y23 : d23)
                        out[packed_to_dc[k01 + y23.first]] += w01 * y23.second;
                }
            }
            uint64_t row_sum = 0;
            for (int b = 0; b < D; ++b) row_sum += out[b];
            if (row_sum != 7962624ULL) {
                cerr << "ERROR: row_sum mismatch at g=" << g << " a=" << a << "\n";
                return 1;
            }
        }
    }

    for (int g = 0; g < D; ++g) {
        int gt = dc_trans[g];
        for (int a = 0; a < D; ++a)
            for (int b = 0; b < D; ++b)
                if (dc4_sizes[a] * L_all[g][a][b] != dc4_sizes[b] * L_all[gt][b][a]) {
                    cerr << "DETAILED BALANCE FAIL at g=" << g << " a=" << a << " b=" << b << "\n";
                    return 1;
                }
    }
    cout << "      100% PASS: 79,507 constantes verificadas con balance detallado exacto.\n";

    ofstream fout(out_path);
    fout << "{\n  \"denom\": 7962624,\n  \"dc_sizes\": [";
    for (int d = 0; d < D; ++d) fout << (d ? "," : "") << dc4_sizes[d];
    fout << "],\n  \"dc_trans\": [";
    for (int d = 0; d < D; ++d) fout << (d ? "," : "") << dc_trans[d];
    fout << "],\n  \"dc_mats\": [";
    for (int d = 0; d < D; ++d) {
        fout << (d ? "," : "") << "[";
        for (int i = 0; i < 4; ++i) {
            fout << (i ? "," : "") << "[";
            for (int j = 0; j < 4; ++j) fout << (j ? "," : "") << (int)dc4[d][i][j];
            fout << "]";
        }
        fout << "]";
    }
    fout << "],\n  \"Hgperp_hist\": [\n";
    bool first = true;
    for (const auto& kv : hist) {
        if (!first) fout << ",\n";
        first = false;
        fout << "    [[";
        for (size_t i = 0; i < kv.first.size(); ++i) fout << (i ? "," : "") << kv.first[i];
        fout << "], " << kv.second << "]";
    }
    fout << "\n  ],\n  \"L_all\": [\n";
    for (int g = 0; g < D; ++g) {
        fout << (g ? ",\n" : "") << "    [";
        for (int a = 0; a < D; ++a) {
            fout << (a ? "," : "") << "[";
            for (int b = 0; b < D; ++b) fout << (b ? "," : "") << L_all[g][a][b];
            fout << "]";
        }
        fout << "]";
    }
    fout << "\n  ]\n}\n";
    fout.close();
    cout << "Exportado: " << out_path << "\n";
    return 0;
}
