// Exact Z_127-reduced branch-and-bound lower-bound prover for PC-90069 (code7, [[1270, 260]]).
// Proves no nontrivial logical operator exists in ker(H_Z) \ row(H_X) of weight <= W (W = 6, 8, 10, 12),
// which together with d_X = d_Z = d and 2 | d proves d >= 14.
// Build: g++ -O3 -std=c++17 src/bnb_lower.cpp -o /tmp/bnb_lower
// Run:   /tmp/bnb_lower submission/certificate.json 12

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static constexpr int N = 1270;
static constexpr int M = 508;
static constexpr int P = 127;
static constexpr int NW = 20;

struct BitVec {
    uint64_t w[NW]{};
    void set(int c) { w[c >> 6] |= (1ULL << (c & 63)); }
    bool get(int c) const { return (w[c >> 6] >> (c & 63)) & 1ULL; }
    void flip(int c) { w[c >> 6] ^= (1ULL << (c & 63)); }
    bool is_zero() const {
        for (int i = 0; i < NW; ++i) if (w[i]) return false;
        return true;
    }
    void xor_with(const BitVec& o) {
        for (int i = 0; i < NW; ++i) w[i] ^= o.w[i];
    }
};

struct RREF {
    std::vector<int> piv_cols;
    std::vector<BitVec> rref_rows;

    void build(std::vector<BitVec> mat) {
        piv_cols.clear();
        int m = (int)mat.size();
        int rk = 0;
        for (int c = 0; c < N; ++c) {
            int p = -1;
            for (int r = rk; r < m; ++r) {
                if (mat[r].get(c)) { p = r; break; }
            }
            if (p == -1) continue;
            std::swap(mat[rk], mat[p]);
            const BitVec pv = mat[rk];
            for (int r = 0; r < m; ++r) {
                if (r != rk && mat[r].get(c)) mat[r].xor_with(pv);
            }
            piv_cols.push_back(c);
            rk++;
        }
        rref_rows.assign(mat.begin(), mat.begin() + rk);
    }

    bool in_span(BitVec v) const {
        for (size_t i = 0; i < piv_cols.size(); ++i) {
            if (v.get(piv_cols[i])) v.xor_with(rref_rows[i]);
        }
        return v.is_zero();
    }
};

static bool parse_matrices(
    const std::string& path,
    std::array<std::array<int, 10>, M>& rows_X,
    std::array<std::array<int, 10>, M>& rows_Z
) {
    std::ifstream fin(path);
    if (!fin) return false;
    std::string txt((std::istreambuf_iterator<char>(fin)), std::istreambuf_iterator<char>());

    auto parse_int_array = [&](const std::string& key, std::vector<int>& vals) -> bool {
        size_t pos = txt.find("\"" + key + "\"");
        if (pos == std::string::npos) return false;
        pos = txt.find('[', pos);
        if (pos == std::string::npos) return false;
        vals.clear();
        int depth = 0;
        for (size_t i = pos; i < txt.size(); ++i) {
            if (txt[i] == '[') depth++;
            else if (txt[i] == ']') {
                depth--;
                if (depth == 0) break;
            } else if (std::isdigit((unsigned char)txt[i])) {
                int v = 0;
                while (i < txt.size() && std::isdigit((unsigned char)txt[i])) {
                    v = v * 10 + (txt[i] - '0');
                    i++;
                }
                i--;
                vals.push_back(v);
            }
        }
        return true;
    };

    std::vector<int> vx, vz;
    if (parse_int_array("exponents_X", vx) && parse_int_array("exponents_Z", vz) &&
        vx.size() == 40 && vz.size() == 40) {
        for (int rb = 0; rb < 4; ++rb) {
            for (int i = 0; i < P; ++i) {
                for (int cb = 0; cb < 10; ++cb) {
                    rows_X[rb * P + i][cb] = cb * P + ((i + vx[rb * 10 + cb]) % P);
                    rows_Z[rb * P + i][cb] = cb * P + ((i + vz[rb * 10 + cb]) % P);
                }
            }
        }
        return true;
    }
    if (parse_int_array("hx", vx) && parse_int_array("hz", vz) &&
        vx.size() == (size_t)(M * 10) && vz.size() == (size_t)(M * 10)) {
        for (int r = 0; r < M; ++r) {
            for (int c = 0; c < 10; ++c) {
                rows_X[r][c] = vx[r * 10 + c];
                rows_Z[r][c] = vz[r * 10 + c];
            }
        }
        return true;
    }
    return false;
}

struct BnBResult {
    int max_w;
    uint64_t nodes;
    uint64_t trivial_stabilizer_leaves;
    bool nontrivial_found;
    double seconds;
};

static BnBResult run_bnb_bound(
    const std::array<std::array<int, 10>, M>& rows_Z,
    const RREF& rref_X,
    int max_w
) {
    auto t0 = std::chrono::steady_clock::now();
    std::array<std::array<int, 4>, N> chk_Z{};
    for (int r = 0; r < M; ++r) {
        for (int c : rows_Z[r]) chk_Z[c][r / P] = r;
    }

    std::array<int, M> parity{};
    std::array<int, 4> u_rb{};
    std::array<int, N> used{};
    BitVec cur_vec;
    uint64_t nodes = 0;
    uint64_t trivial_hits = 0;
    bool nontrivial = false;

    auto dfs = [&](auto& self, int w_cur) -> void {
        if (nontrivial) return;
        nodes++;
        int rem = max_w - w_cur;
        int lb = std::max({u_rb[0], u_rb[1], u_rb[2], u_rb[3]});
        if (lb > rem) return;
        if (lb == 0 && w_cur > 0) {
            if (rref_X.in_span(cur_vec)) {
                trivial_hits++;
            } else {
                nontrivial = true;
            }
            return;
        }
        if (rem == 0) return;

        int best_r = -1;
        int best_fc = 100;
        for (int r = 0; r < M; ++r) {
            if (parity[r]) {
                int fc = 0;
                for (int c : rows_Z[r]) if (used[c] == 0) fc++;
                if (fc == 0) return;
                if (fc < best_fc) {
                    best_fc = fc;
                    best_r = r;
                    if (fc == 1) break;
                }
            }
        }
        if (best_r == -1) return;

        int c_pick = -1;
        for (int c : rows_Z[best_r]) {
            if (used[c] == 0) { c_pick = c; break; }
        }
        used[c_pick] = 1;
        cur_vec.flip(c_pick);
        for (int b = 0; b < 4; ++b) {
            int rr = chk_Z[c_pick][b];
            u_rb[b] += parity[rr] ? -1 : 1;
            parity[rr] ^= 1;
        }
        self(self, w_cur + 1);
        cur_vec.flip(c_pick);
        for (int b = 0; b < 4; ++b) {
            int rr = chk_Z[c_pick][b];
            u_rb[b] += parity[rr] ? -1 : 1;
            parity[rr] ^= 1;
        }
        if (!nontrivial && best_fc > 1) {
            used[c_pick] = 2;
            self(self, w_cur);
        }
        used[c_pick] = 0;
    };

    for (int a = 0; a < 9 && !nontrivial; ++a) {
        for (int k = 0; k < a; ++k) used[rows_Z[0][k]] = 2;
        int c0 = rows_Z[0][a];
        used[c0] = 1;
        cur_vec.flip(c0);
        for (int b = 0; b < 4; ++b) {
            int rr = chk_Z[c0][b];
            parity[rr] ^= 1;
            u_rb[b] += 1;
        }
        dfs(dfs, 1);
        cur_vec.flip(c0);
        for (int b = 0; b < 4; ++b) {
            int rr = chk_Z[c0][b];
            parity[rr] ^= 1;
            u_rb[b] -= 1;
        }
        for (int k = 0; k <= a; ++k) used[rows_Z[0][k]] = 0;
    }

    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return {max_w, nodes, trivial_hits, nontrivial, sec};
}

int main(int argc, char** argv) {
    std::string path = (argc > 1) ? argv[1] : "submission/certificate.json";
    int max_w_limit = (argc > 2) ? std::stoi(argv[2]) : 12;

    std::array<std::array<int, 10>, M> rows_X, rows_Z;
    if (!parse_matrices(path, rows_X, rows_Z)) {
        std::cerr << "Failed to load code7 matrices from " << path << "\n";
        return 1;
    }
    std::vector<BitVec> hx_vecs(M);
    for (int r = 0; r < M; ++r) {
        for (int c : rows_X[r]) hx_vecs[r].set(c);
    }
    RREF rref_X;
    rref_X.build(hx_vecs);
    if (rref_X.piv_cols.size() != 505) {
        std::cerr << "Unexpected rank(H_X)=" << rref_X.piv_cols.size() << "\n";
        return 2;
    }

    for (int w = 6; w <= max_w_limit; w += 2) {
        BnBResult res = run_bnb_bound(rows_Z, rref_X, w);
        std::cout << "W<=" << std::setw(2) << res.max_w
                  << " | nodes=" << res.nodes
                  << " | trivial_leaves=" << res.trivial_stabilizer_leaves
                  << " | nontrivial=" << (res.nontrivial_found ? "YES" : "NO")
                  << " | time=" << std::fixed << std::setprecision(4) << res.seconds << "s\n";
        if (res.nontrivial_found) return 3;
    }
    return 0;
}
