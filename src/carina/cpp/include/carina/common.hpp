#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <zlib.h>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace carina {

static inline char comp_base(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'A';
    }
}

static inline uint8_t base2code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 0;
    }
}

static inline char code2base(uint8_t b) {
    static const char T[4] = {'A', 'C', 'G', 'T'};
    return T[b & 3];
}

static inline std::string revcomp(const std::string& s) {
    std::string rc(s.size(), 'A');
    size_t n = s.size();
    for (size_t i = 0; i < n; ++i) {
        rc[i] = comp_base(s[n - 1 - i]);
    }
    return rc;
}

static inline std::string sanitize_seq(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        switch (c) {
            case 'A': case 'a': out.push_back('A'); break;
            case 'C': case 'c': out.push_back('C'); break;
            case 'G': case 'g': out.push_back('G'); break;
            case 'T': case 't': out.push_back('T'); break;
            default: out.push_back('A'); break;
        }
    }
    return out;
}

// Deterministic 64-bit SplitMix hash
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Deterministic 128-bit sequence hash for collision-free canonical sorting
struct Hash128 {
    uint64_t h1 = 0, h2 = 0;
    bool operator<(const Hash128& o) const {
        return h1 < o.h1 || (h1 == o.h1 && h2 < o.h2);
    }
    bool operator==(const Hash128& o) const {
        return h1 == o.h1 && h2 == o.h2;
    }
};

static inline Hash128 hash_seq128(const std::string& s) {
    uint64_t h1 = 0x243f6a8885a308d3ULL ^ (uint64_t)s.size();
    uint64_t h2 = 0x13198a2e03707344ULL ^ ((uint64_t)s.size() * 0x9e3779b97f4a7c15ULL);
    for (size_t i = 0; i < s.size(); ++i) {
        uint64_t c = (uint64_t)(unsigned char)s[i];
        h1 = splitmix64(h1 ^ (c + (i * 0x517cc1b727220a95ULL)));
        h2 = splitmix64((h2 + (c * 0x94d049bb133111ebULL)) ^ (i << 7));
    }
    return {h1, h2};
}

// Lossless Run-Length Encoding (RLE) Bijection: S <-> (B, r)
struct RLESeq {
    std::string bases;
    std::vector<uint16_t> runs;
    int raw_len = 0;
};

static inline RLESeq rle_encode(const std::string& s) {
    RLESeq r;
    r.raw_len = (int)s.size();
    if (s.empty()) return r;
    r.bases.reserve(s.size() * 3 / 4 + 4);
    r.runs.reserve(s.size() * 3 / 4 + 4);
    char cur = s[0];
    uint16_t cnt = 1;
    for (size_t i = 1; i < s.size(); ++i) {
        if (s[i] == cur && cnt < 65000) {
            ++cnt;
        } else {
            r.bases.push_back(cur);
            r.runs.push_back(cnt);
            cur = s[i];
            cnt = 1;
        }
    }
    r.bases.push_back(cur);
    r.runs.push_back(cnt);
    return r;
}

static inline std::string rle_decode(const RLESeq& r) {
    std::string s;
    s.reserve(r.raw_len > 0 ? r.raw_len : r.bases.size() * 2);
    for (size_t i = 0; i < r.bases.size(); ++i) {
        s.append(r.runs[i], r.bases[i]);
    }
    return s;
}

static inline RLESeq rle_revcomp(const RLESeq& r) {
    RLESeq out;
    out.raw_len = r.raw_len;
    size_t n = r.bases.size();
    out.bases.resize(n);
    out.runs.resize(n);
    for (size_t i = 0; i < n; ++i) {
        out.bases[i] = comp_base(r.bases[n - 1 - i]);
        out.runs[i] = r.runs[n - 1 - i];
    }
    return out;
}

// Booth's O(n) lexicographically minimal rotation for bit-exact circular canonicalization
static inline int booth_min_rotation(const std::string& s) {
    int n = (int)s.size();
    if (n <= 1) return 0;
    std::string ss = s + s;
    std::vector<int> f(2 * n, -1);
    int k = 0;
    for (int j = 1; j < 2 * n; ++j) {
        char sj = ss[j];
        int i = f[j - k - 1];
        while (i != -1 && sj != ss[k + i + 1]) {
            if (sj < ss[k + i + 1]) k = j - i - 1;
            i = f[i];
        }
        if (sj != ss[k + i + 1]) {
            if (sj < ss[k]) k = j;
            f[j - k] = -1;
        } else {
            f[j - k] = i + 1;
        }
    }
    return k;
}

static inline std::string canonicalize_contig(const std::string& s, bool is_circular) {
    if (s.empty()) return s;
    std::string rc = revcomp(s);
    if (!is_circular) {
        return (s <= rc) ? s : rc;
    }
    int r1 = booth_min_rotation(s);
    std::string rot1 = s.substr(r1) + s.substr(0, r1);
    int r2 = booth_min_rotation(rc);
    std::string rot2 = rc.substr(r2) + rc.substr(0, r2);
    return (rot1 <= rot2) ? rot1 : rot2;
}

struct RawRead {
    std::string seq;
    std::string qual;
    double mean_q = 20.0;
    int regime = 0;
    int mate_id = -1;       // index into canonical reads vector (-1 if unpaired)
    bool mate_same_dir = false; // relative orientation of mates after individual canonicalization
    bool flipped_canon = false; // whether read was reverse-complemented during canonicalization
    Hash128 h;
};

static inline double compute_mean_q(const std::string& qual) {
    if (qual.empty()) return 20.0;
    double sum = 0.0;
    for (char c : qual) {
        int q = (int)(unsigned char)c - 33;
        if (q < 2) q = 2;
        if (q > 60) q = 60;
        sum += q;
    }
    return sum / (double)qual.size();
}

static inline bool gz_readline(gzFile gz, std::string& line, std::vector<char>& buf) {
    line.clear();
    while (true) {
        char* r = gzgets(gz, buf.data(), (int)buf.size());
        if (!r) return !line.empty();
        size_t len = std::strlen(r);
        if (len > 0 && r[len - 1] == '\n') {
            --len;
            if (len > 0 && r[len - 1] == '\r') --len;
            line.append(r, len);
            return true;
        }
        line.append(r, len);
        if (gzeof(gz)) return !line.empty();
    }
}


// Native zero-dependency BAM / uBAM reader over BGZF/zlib stream (ignores any alignment fields;
// skips secondary/supplementary flags 0x900 so every physical read is ingested exactly once!)
static inline bool read_bam_zlib(const std::string& path, std::vector<std::pair<std::string, std::string>>& out) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    gzbuffer(gz, 1 << 20);
    auto read_exact = [&](void* dst, size_t n) -> bool {
        uint8_t* p = static_cast<uint8_t*>(dst);
        size_t got = 0;
        while (got < n) {
            int r = gzread(gz, p + got, (unsigned)std::min<size_t>(n - got, 1u << 24));
            if (r <= 0) return false;
            got += (size_t)r;
        }
        return true;
    };
    char magic[4];
    if (!read_exact(magic, 4) || std::memcmp(magic, "BAM\1", 4) != 0) {
        gzclose(gz);
        return false;
    }
    uint32_t l_text = 0;
    if (!read_exact(&l_text, 4)) { gzclose(gz); return false; }
    if (l_text > 0) {
        std::vector<char> hdr(l_text);
        if (!read_exact(hdr.data(), l_text)) { gzclose(gz); return false; }
    }
    int32_t n_ref = 0;
    if (!read_exact(&n_ref, 4)) { gzclose(gz); return false; }
    for (int32_t i = 0; i < n_ref; ++i) {
        uint32_t l_name = 0, l_ref = 0;
        if (!read_exact(&l_name, 4)) { gzclose(gz); return false; }
        std::vector<char> rname(l_name);
        if (l_name > 0 && !read_exact(rname.data(), l_name)) { gzclose(gz); return false; }
        if (!read_exact(&l_ref, 4)) { gzclose(gz); return false; }
    }
    static const char BAM_NT16[16] = {'=','A','C','M','G','R','S','V','T','W','Y','H','K','D','B','N'};
    std::vector<uint8_t> rec;
    uint32_t block_size = 0;
    while (true) {
        int r = gzread(gz, &block_size, 4);
        if (r == 0) break;
        if (r != 4) { gzclose(gz); return false; }
        if (block_size < 32) { gzclose(gz); return false; }
        rec.resize(block_size);
        if (!read_exact(rec.data(), block_size)) { gzclose(gz); return false; }
        uint8_t l_read_name = rec[8];
        uint16_t n_cigar_op = 0;
        uint16_t flag = 0;
        int32_t l_seq = 0;
        std::memcpy(&n_cigar_op, rec.data() + 12, 2);
        std::memcpy(&flag, rec.data() + 14, 2);
        std::memcpy(&l_seq, rec.data() + 16, 4);
        if ((flag & 0x900u) != 0u || l_seq <= 0) continue; // skip secondary/supplementary
        size_t seq_off = 32u + (size_t)l_read_name + 4u * (size_t)n_cigar_op;
        size_t seq_bytes = ((size_t)l_seq + 1u) / 2u;
        size_t qual_off = seq_off + seq_bytes;
        if (qual_off + (size_t)l_seq > block_size) continue;
        std::string seq((size_t)l_seq, 'A');
        for (int32_t i = 0; i < l_seq; ++i) {
            uint8_t b = rec[seq_off + (size_t)(i >> 1)];
            uint8_t nibble = (i & 1) ? (b & 0x0Fu) : (b >> 4);
            seq[(size_t)i] = BAM_NT16[nibble & 0x0Fu];
        }
        std::string qual((size_t)l_seq, 'I');
        bool missing_qual = (rec[qual_off] == 0xFFu);
        if (!missing_qual) {
            for (int32_t i = 0; i < l_seq; ++i) {
                uint8_t qv = rec[qual_off + (size_t)i];
                if (qv > 93) qv = 93;
                qual[(size_t)i] = (char)(qv + 33);
            }
        }
        // If aligned reverse-strand record, reverse-complement back to original read orientation
        if ((flag & 0x10u) != 0u && (flag & 0x4u) == 0u) {
            seq = revcomp(seq);
            std::reverse(qual.begin(), qual.end());
        }
        out.emplace_back(sanitize_seq(seq), std::move(qual));
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_ok = (gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    int close_rc = gzclose(gz);
    return eof_ok && close_rc == Z_OK;
}


// Streaming O(1)-RAM BAM peek: scans primary reads until any read >= long_bp or verified EOF
static inline bool peek_bam_zlib(const std::string& path, size_t long_bp, size_t& n_seen, bool& has_long) {
    n_seen = 0; has_long = false;
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    gzbuffer(gz, 1 << 18);
    auto read_exact = [&](void* dst, size_t n) -> bool {
        uint8_t* p = static_cast<uint8_t*>(dst);
        size_t got = 0;
        while (got < n) {
            int r = gzread(gz, p + got, (unsigned)std::min<size_t>(n - got, 1u << 22));
            if (r <= 0) return false;
            got += (size_t)r;
        }
        return true;
    };
    char magic[4];
    if (!read_exact(magic, 4) || std::memcmp(magic, "BAM\1", 4) != 0) { gzclose(gz); return false; }
    uint32_t l_text = 0;
    if (!read_exact(&l_text, 4)) { gzclose(gz); return false; }
    if (l_text > 0) { std::vector<char> hdr(l_text); if (!read_exact(hdr.data(), l_text)) { gzclose(gz); return false; } }
    int32_t n_ref = 0;
    if (!read_exact(&n_ref, 4)) { gzclose(gz); return false; }
    for (int32_t i = 0; i < n_ref; ++i) {
        uint32_t l_name = 0, l_ref = 0;
        if (!read_exact(&l_name, 4)) { gzclose(gz); return false; }
        std::vector<char> rname(l_name);
        if (l_name > 0 && !read_exact(rname.data(), l_name)) { gzclose(gz); return false; }
        if (!read_exact(&l_ref, 4)) { gzclose(gz); return false; }
    }
    std::vector<uint8_t> rec;
    uint32_t block_size = 0;
    while (true) {
        int r = gzread(gz, &block_size, 4);
        if (r == 0) break;
        if (r != 4 || block_size < 32) { gzclose(gz); return false; }
        rec.resize(block_size);
        if (!read_exact(rec.data(), block_size)) { gzclose(gz); return false; }
        uint16_t flag = 0; int32_t l_seq = 0;
        std::memcpy(&flag, rec.data() + 14, 2);
        std::memcpy(&l_seq, rec.data() + 16, 4);
        if ((flag & 0x900u) != 0u || l_seq <= 0) continue;
        ++n_seen;
        if ((size_t)l_seq >= long_bp) { has_long = true; break; }
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_ok = has_long || ((gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END));
    int close_rc = gzclose(gz);
    return eof_ok && (has_long || close_rc == Z_OK);
}

static inline bool is_bam_file(const std::string& path) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    char magic[4] = {0, 0, 0, 0};
    int r = gzread(gz, magic, 4);
    gzclose(gz);
    return r == 4 && std::memcmp(magic, "BAM\1", 4) == 0;
}

static inline bool read_fastq_file(const std::string& path, std::vector<std::pair<std::string, std::string>>& out) {
    if (is_bam_file(path)) return read_bam_zlib(path, out);
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) return false;
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(65536);
    std::string line, seq, qual;
    while (gz_readline(gz, line, buf)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            std::string s, p, q;
            if (!gz_readline(gz, s, buf)) break;
            if (!gz_readline(gz, p, buf)) break;
            if (!gz_readline(gz, q, buf)) break;
            if (s.empty()) continue;
            s = sanitize_seq(s);
            if (q.size() != s.size()) q.assign(s.size(), 'I');
            out.emplace_back(std::move(s), std::move(q));
        } else if (line[0] == '>') {
            // FASTA record (possibly multi-line)
            if (!seq.empty()) {
                seq = sanitize_seq(seq);
                out.emplace_back(seq, std::string(seq.size(), 'I'));
                seq.clear();
            }
            while (gz_readline(gz, line, buf)) {
                if (line.empty()) continue;
                if (line[0] == '>') {
                    if (!seq.empty()) {
                        seq = sanitize_seq(seq);
                        out.emplace_back(seq, std::string(seq.size(), 'I'));
                        seq.clear();
                    }
                } else {
                    seq += line;
                }
            }
            if (!seq.empty()) {
                seq = sanitize_seq(seq);
                out.emplace_back(seq, std::string(seq.size(), 'I'));
                seq.clear();
            }
            break;
        }
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_ok = (gzeof(gz) != 0) && (gz_err == Z_OK || gz_err == Z_STREAM_END);
    int close_rc = gzclose(gz);
    if (!eof_ok || close_rc != Z_OK) {
        std::cerr << "[ERROR] Corrupt or truncated compressed input: " << path << "\n";
        return false;
    }
    return true;
}

// Load reads and canonicalize both read strand and order for 100% bit-exact permutation & RC invariance
static inline std::vector<RawRead> load_canonical_reads(const std::string& fq1, const std::string& fq2) {
    std::vector<std::pair<std::string, std::string>> r1, r2;
    if (!read_fastq_file(fq1, r1)) {
        std::cerr << "[ERROR] Cannot open or read " << fq1 << "\n";
        std::exit(2);
    }
    bool paired = false;
    if (!fq2.empty()) {
        if (!read_fastq_file(fq2, r2)) {
            std::cerr << "[ERROR] Cannot open paired-end file " << fq2 << "\n";
            std::exit(2);
        }
        if (r2.size() != r1.size()) {
            std::cerr << "[ERROR] Paired-end read counts differ: " << r1.size() << " vs " << r2.size() << "\n";
            std::exit(2);
        }
        paired = true;
    }

    struct TempRead {
        std::string seq;
        std::string qual;
        double mean_q;
        Hash128 h;
        int orig_idx;
        int pair_idx;
        bool flipped;
    };

    std::vector<TempRead> tmp;
    tmp.reserve(r1.size() + r2.size());

    auto add_one = [&](const std::string& s, const std::string& q, int orig_idx, int pair_idx) {
        std::string rc = revcomp(s);
        bool flip = (rc < s);
        std::string cs = flip ? rc : s;
        std::string cq = q;
        if (flip) std::reverse(cq.begin(), cq.end());
        TempRead tr;
        tr.mean_q = compute_mean_q(cq);
        tr.h = hash_seq128(cs);
        tr.seq = std::move(cs);
        tr.qual = std::move(cq);
        tr.orig_idx = orig_idx;
        tr.pair_idx = pair_idx;
        tr.flipped = flip;
        tmp.push_back(std::move(tr));
    };

    if (!paired) {
        for (size_t i = 0; i < r1.size(); ++i) {
            add_one(r1[i].first, r1[i].second, (int)i, -1);
        }
    } else {
        for (size_t i = 0; i < r1.size(); ++i) {
            add_one(r1[i].first, r1[i].second, (int)(2 * i), (int)i);
            add_one(r2[i].first, r2[i].second, (int)(2 * i + 1), (int)i);
        }
    }

    // For paired reads, build canonical sort key that depends only on the pair's unordered canonical sequences
    std::vector<int> order(tmp.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        const auto& A = tmp[a];
        const auto& B = tmp[b];
        if (A.seq.size() != B.seq.size()) return A.seq.size() < B.seq.size();
        if (!(A.h == B.h)) return A.h < B.h;
        if (A.seq != B.seq) return A.seq < B.seq;
        // Tie-break by mate's canonical hash if paired (order-invariant!)
        if (paired && A.pair_idx >= 0 && B.pair_idx >= 0) {
            int ma = (a ^ 1);
            int mb = (b ^ 1);
            if (!(tmp[ma].h == tmp[mb].h)) return tmp[ma].h < tmp[mb].h;
        }
        return A.qual < B.qual;
    });

    std::vector<int> inv_order(tmp.size());
    for (size_t i = 0; i < order.size(); ++i) inv_order[order[i]] = (int)i;

    std::vector<RawRead> reads(tmp.size());
    for (size_t i = 0; i < order.size(); ++i) {
        int oi = order[i];
        reads[i].seq = std::move(tmp[oi].seq);
        reads[i].qual = std::move(tmp[oi].qual);
        reads[i].mean_q = tmp[oi].mean_q;
        reads[i].h = tmp[oi].h;
        reads[i].flipped_canon = tmp[oi].flipped;
        if (paired && tmp[oi].pair_idx >= 0) {
            int mate_oi = (oi ^ 1);
            reads[i].mate_id = inv_order[mate_oi];
            // Original Illumina FR pair: R1 is +, R2 is - (inward-facing).
            // If neither or both flipped, they remain opposite strands (mate_same_dir = false).
            // If exactly one flipped, they are now on the same canonical strand (mate_same_dir = true).
            reads[i].mate_same_dir = (tmp[oi].flipped != tmp[mate_oi].flipped);
        }
    }
    return reads;
}

// Template: unified unit entering the Fuzzy Overlap Manifold (either long read or short SA-LCP super-read)
struct Template {
    int id = 0;
    std::string seq;
    RLESeq rle;
    int regime = 0;
    double err_rate = 0.01;     // estimated per-base error rate
    double rle_err_rate = 0.005;// estimated RLE base error rate
    double hp_sigma = 0.25;     // run-length noise std
    double weight = 1.0;        // read support weight (1.0 for single long read; depth for super-read)
    int support_reads = 1;
    bool is_superread = false;
    bool is_chimeric = false;
    bool flipped_canon = false;
    Hash128 h;
};

struct MateHyperedge {
    int u = -1, v = -1;     // template IDs
    int off_u = 0, off_v = 0;
    bool dir_u = true, dir_v = true; // orientation of read on template u / v (true = +)
    bool same_strand = false;        // true if mate reads have same canonical strand on original DNA
    // For Illumina FR pair: if read1 is on + of u near end, read2 should be on - of v near start
};

} // namespace carina
