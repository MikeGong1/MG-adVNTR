// Match samtools 1.9 bam2fq -f 4 followed by the existing FASTA conversion.
// Only conflicting primary copies of a name/part need quality information.
// A second cursor then reads qualities in ordinal order, without a CRAM seek
// or an assumption about where unplaced or mapped-mate records are stored.
#include <htslib/sam.h>
#ifdef ADVNTR_HTSLIB_125
// Only the CRAM record layout and read declarations are needed here.
// The all-in-one 1.25 C header also defines C-only allocation helpers.
#include <cram/cram_samtools.h>
#include <header.h>
#include <cram/cram_structs.h>
#include <cram/cram_decode.h>
#else
#include <cram/cram.h>
#endif
#include <functional>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
bool selected(int flags) {
    return (flags & BAM_FUNMAP) && !(flags & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY));
}

class Records {
    const char *path, *fasta;
    samFile* file = nullptr;
    bam_hdr_t* header = nullptr;
    int fields;
 public:
    uint64_t ordinal = 0;
    bam1_t* read = bam_init1();

    Records(const char* path, const char* fasta, int fields)
      : path(path), fasta(fasta), fields(fields) {}
    ~Records() {
        bam_destroy1(read);
        if (header) bam_hdr_destroy(header);
        if (file) sam_close(file);
    }
    bool next(bool unmapped_only = false) {
        if (!file) {
            file = sam_open(path, "r");
            if (!file || hts_set_fai_filename(file, fasta) < 0 ||
                hts_set_opt(file, CRAM_OPT_REQUIRED_FIELDS, fields) < 0 ||
                hts_set_opt(file, CRAM_OPT_DECODE_MD, 0) < 0 ||
                !(header = sam_hdr_read(file)))
                throw std::runtime_error("Cannot initialize CRAM input");
        }
        if (unmapped_only && file->is_cram) {
            // In the tested HTSlib 1.9 and 1.25 builds, cram_get_seq advances by
            // one decoded record. Rewind that slot for every candidate so
            // HTSlib still generates its name, bases and flags. Never skip
            // an ordinal in the quality stream used for conflicting names.
            auto fd = file->fp.cram;
            for (;;) {
                auto rec = cram_get_seq(fd);
                if (!rec) {
                    if (cram_eof(fd) != 1) throw std::runtime_error("Cannot decode CRAM record");
                    return false;
                }
                // Retain sam_read1 for generated names, long names (the
                // padded length must fit uint8_t in 1.9), and tag validation.
                const bool plain = rec->name_len > 0 && rec->name_len < 252 &&
                                   rec->rg == -1 && !rec->aux_size && rec->s->seqs_blk->data;
                if (selected(rec->flags) || !plain) {
                    --rec->s->curr_rec;
                    break;
                }
                ++ordinal;
            }
        }
        int rc = sam_read1(file, header, read);
        if (rc < -1) throw std::runtime_error("Cannot decode CRAM record");
        if (rc < 0) return false;
        ++ordinal;
        return true;
    }
    bool has_quality(uint64_t target) {
        while (ordinal < target)
            if (!next()) throw std::runtime_error("Incomplete quality stream");
        return read->core.l_qseq && bam_get_qual(read)[0] != 0xff;
    }
};

struct Candidate {
    uint64_t ordinal;
    int part;
    std::string sequence;
};

using ReadSink = std::function<void(const std::string&, int, const std::string&)>;

void flush_group(const std::string& name, const std::vector<Candidate>& group,
                 Records& quals, const ReadSink& emit) {
    const Candidate* chosen[3] = {};
    bool conflict = false;
    for (const auto& rec : group) {
        const auto*& first = chosen[rec.part];
        if (!first) first = &rec;
        else if (first->sequence != rec.sequence) conflict = true;
    }
    if (conflict) {
        bool has_qual[3] = {};
        for (const auto& rec : group) {
            if (!has_qual[rec.part] && quals.has_quality(rec.ordinal)) {
                chosen[rec.part] = &rec;
                has_qual[rec.part] = true;
            }
        }
    }
    for (int part : {1, 2, 0}) {
        if (!chosen[part]) continue;
        emit(name, part, chosen[part]->sequence);
    }
}

std::string sequence(const bam1_t* read) {
    const bool reverse = read->core.flag & BAM_FREVERSE;
    const uint8_t* packed = bam_get_seq(read);
    const int n = read->core.l_qseq;
    std::string result(n, 'N');
    for (int i = 0; i < n; ++i) {
        int base = bam_seqi(packed, i);
        // Complement the A/C/G/T bit set, including ambiguity codes.
        if (reverse) base = (base & 1)*8 + (base & 2)*2 + (base & 4)/2 + (base & 8)/8;
        result[reverse ? n-1-i : i] = seq_nt16_str[base];
    }
    return result;
}
} // namespace

void scan_unmapped(const char* path, const char* reference, const ReadSink& emit) {
    Records bases(path, reference, SAM_QNAME | SAM_FLAG | SAM_SEQ);
    Records quals(path, reference, SAM_FLAG | SAM_QUAL);
    std::vector<Candidate> group;
    std::string name;
    while (bases.next(true)) {
        const auto b = bases.read;
        const auto flag = b->core.flag;
        if (!selected(flag)) continue;
        if (name != bam_get_qname(b)) {
            flush_group(name, group, quals, emit);
            group.clear();
            name = bam_get_qname(b);
        }
        const int ends = flag & (BAM_FREAD1 | BAM_FREAD2);
        const int part = ends == BAM_FREAD1 ? 1 : ends == BAM_FREAD2 ? 2 : 0;
        group.push_back({bases.ordinal, part, sequence(b)});
    }
    flush_group(name, group, quals, emit);
    if (std::getenv("ADVNTR_CPU_REPORT"))
        std::cerr << "CRAM records " << bases.ordinal << " quality cursor " << quals.ordinal << '\n';
}

#ifndef ADVNTR_STREAM
int main(int argc, char** argv) try {
    if (argc != 3) return 2;
    std::ios::sync_with_stdio(false);
    scan_unmapped(argv[1], argv[2], [](const std::string& name, int part, const std::string& seq) {
        std::cout << '>' << name;
        if (part) std::cout << '/' << part;
        std::cout << '\n' << seq << '\n';
    });
    std::cout.flush();
    if (!std::cout) throw std::runtime_error("Cannot write FASTA output");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
#endif
