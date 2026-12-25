#include "stitch_detail.hpp"

#include <algorithm>

// Algorithm transcribed from STAR 2.7.11b/source/extendAlign.cpp.
// Keep branch order, score arithmetic, and candidate tie rules aligned with STAR.
namespace krinon::star2711b::stitch_detail {

// Extend in the supplied read and genome directions. Local extension
// records the best prefix that still fits the mismatch budget. Forced
// extension must reach the read boundary or the mate spacer.
bool extendAlign(const char* read, const char* genome, uint read_start, uint genome_start, int read_step,
                 int genome_step, uint length, uint previous_length, uint previous_mismatches,
                 uint maximum_mismatches, double mismatch_fraction, bool extendToEnd, Transcript* result) {

    int score = 0, nMatch = 0, nMM = 0;
    result->maxScore = 0;

    read = read + read_start;
    genome = genome + genome_start;

    if (extendToEnd) { // end to end extension

        int extended;
        for (extended = 0; extended < (int)length; extended++) {
            const auto read_offset = read_step * extended;
            const auto genome_offset = genome_step * extended;

            if ((genome_start + genome_offset) == (uint)(-1) ||
                genome[genome_offset] == 5) { // prohibit extension through chr boundary
                result->extendL = 0;
                result->maxScore = -999999999;
                result->nMatch = 0;
                result->nMM = maximum_mismatches + 1;
                return true;
            }
            if (read[read_offset] == MARK_FRAG_SPACER_BASE)
                break; // no extension through the spacer between fragments

            if (read[read_offset] > 3 || genome[genome_offset] > 3)
                continue; // no penalties for Ns in reads or genome

            if (genome[genome_offset] == read[read_offset]) { // Match
                nMatch++;
                score += scoreMatch;
            } else {
                nMM++;
                score -= scoreMatch;
            }
        }

        if (extended > 0) {
            result->extendL = extended;
            result->maxScore = score;
            result->nMatch = nMatch;
            result->nMM = nMM;
            return true;
        } else {
            return false;
        }
    }

    for (int i = 0; i < (int)length; i++) {
        const auto read_offset = read_step * i;
        const auto genome_offset = genome_step * i;

        if ((genome_start + genome_offset) == (uint)(-1) || genome[genome_offset] == 5 ||
            read[read_offset] == MARK_FRAG_SPACER_BASE)
            break; // no extension through chr boundary, or through the spacer between fragments
        if (read[read_offset] > 3 || genome[genome_offset] > 3)
            continue; // no penalties for Ns in reads or genome

        if (genome[genome_offset] == read[read_offset]) { // Match
            nMatch++;
            score += scoreMatch;
            // The fractional budget can grow as the prefix gets longer.
            // Missing it here does not rule out the next maximum.
            if (score > result->maxScore &&
                nMM + previous_mismatches <= std::min(mismatch_fraction * double(previous_length + i + 1),
                                                      double(maximum_mismatches))) {
                result->extendL = i + 1;
                result->maxScore = score;
                result->nMatch = nMatch;
                result->nMM = nMM;
            }
        } else {
            if (nMM + previous_mismatches >=
                std::min(mismatch_fraction * double(previous_length + length), double(maximum_mismatches)))
                break;
            nMM++;
            score -= scoreMatch;
        }
    }

    return result->extendL > 0;
}

} // namespace krinon::star2711b::stitch_detail
