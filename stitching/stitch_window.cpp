#include "stitch_detail.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

// Algorithm from STAR 2.7.11b/source/stitchWindowAligns.cpp. Preserve branch order, score
// arithmetic and tie handling.
namespace krinon::star2711b::stitch_detail {

namespace {

// Remove contained alignments in visitation order. The extra workspace slot holds the incoming
// transcript while pointers move into score order.
void retainTranscript(Transcript& incoming, Transcript** ordered, uint& count, uint limit) {
    incoming.mappedLength = incoming.rLength;
    for (uint i = 0; i < count;) {
        const auto& old = *ordered[i];
        const auto overlap = blocksOverlap(incoming, old);
        if (overlap == incoming.mappedLength && incoming.maxScore < old.maxScore) return;
        if (overlap != old.mappedLength) {
            ++i;
            continue;
        }
        auto* removed = ordered[i];
        std::move(ordered + i + 1, ordered + count, ordered + i);
        ordered[--count] = removed;
    }

    uint position = 0;
    for (; position < count; ++position) {
        const auto& old = *ordered[position];
        if (incoming.maxScore > old.maxScore ||
            (incoming.maxScore == old.maxScore && incoming.gLength < old.gLength))
            break;
    }
    auto* slot = ordered[count];
    std::move_backward(ordered + position, ordered + count, ordered + count + 1);
    ordered[position] = slot;
    *slot = incoming;
    if (count < limit) ++count;
}

// Finalize a leaf in place. Extension order affects the mismatch budget,
// and even a discarded single-mate transcript can update the mate maximum.
void finishTranscript(int Score, uint tR2, uint tG2, Transcript& trA, uint Lread, const char* R,
                      const Genome& mapGen, const Parameters& P, Transcript** wTr, uint* nWinTr,
                      ReadAlign* RA) {
    Transcript trAstep1;

    // Extend the original 5-prime end first, accounting for strand.
    int vOrder[2];

#if EXTEND_ORDER == 1
    if (trA.roStr == 0) {
        vOrder[0] = 0;
        vOrder[1] = 1;
    } else {
        vOrder[0] = 1;
        vOrder[1] = 0;
    }
#elif EXTEND_ORDER == 2
    vOrder[0] = 0;
    vOrder[1] = 1;
#else
#error "EXTEND_ORDER value unrecognized"
#endif

    for (int iOrd = 0; iOrd < 2; iOrd++) {

        switch (vOrder[iOrd]) {

        case 0:

            if (trA.rStart > 0) { // Extend the leading read flank.
                trAstep1.reset();
                uint imate = trA.exons[0][EX_iFrag];
                if (extendAlign(R, mapGen.G, trA.rStart - 1, trA.gStart - 1, -1, -1, trA.rStart,
                                tR2 - trA.rStart + 1, trA.nMM, RA->outFilterMismatchNmaxTotal,
                                P.outFilterMismatchNoverLmax,
                                P.alignEndsType.ext[imate][(int)(trA.Str != imate)],
                                &trAstep1)) {

                    trA.add(&trAstep1);
                    Score += trAstep1.maxScore;

                    trA.exons[0][EX_R] = trA.rStart = trA.rStart - trAstep1.extendL;
                    trA.exons[0][EX_G] = trA.gStart = trA.gStart - trAstep1.extendL;
                    trA.exons[0][EX_L] += trAstep1.extendL;
                }
            }
            break;

        case 1:

            if (tR2 < Lread) { // Extend the trailing read flank.
                trAstep1.reset();
                uint imate = trA.exons[trA.nExons - 1][EX_iFrag];
                if (extendAlign(R, mapGen.G, tR2 + 1, tG2 + 1, +1, +1, Lread - tR2 - 1,
                                tR2 - trA.rStart + 1, trA.nMM, RA->outFilterMismatchNmaxTotal,
                                P.outFilterMismatchNoverLmax,
                                P.alignEndsType.ext[imate][(int)(imate == trA.Str)],
                                &trAstep1)) {

                    trA.add(&trAstep1);
                    Score += trAstep1.maxScore;

                    tR2 += trAstep1.extendL;
                    tG2 += trAstep1.extendL;

                    trA.exons[trA.nExons - 1][EX_L] +=
                        trAstep1.extendL;
                }
            }
        }
    }

    if (!P.alignSoftClipAtReferenceEnds.yes &&
        ((trA.exons[trA.nExons - 1][EX_G] + Lread - trA.exons[trA.nExons - 1][EX_R]) >
             (mapGen.chrStart[trA.Chr] + mapGen.chrLength[trA.Chr]) ||
         trA.exons[0][EX_G] < (mapGen.chrStart[trA.Chr] + trA.exons[0][EX_R]))) {
        return; // Soft clipping must fit within the chromosome.
    }

    trA.rLength = 0;
    for (uint isj = 0; isj < trA.nExons; isj++) {
        trA.rLength += trA.exons[isj][EX_L];
    }
    trA.gLength = tG2 + 1 - trA.gStart;

    // Check both overhangs at each junction. Repeats reduce the usable length at novel junctions.
    for (uint isj = 0; isj < trA.nExons - 1;
         isj++) {
        if (trA.canonSJ[isj] >= 0) {
            if (trA.sjAnnot[isj] == 1) {
                if ((trA.exons[isj][EX_L] < P.alignSJDBoverhangMin &&
                     (isj == 0 || trA.canonSJ[isj - 1] == -3 ||
                      (trA.sjAnnot[isj - 1] == 0 && trA.canonSJ[isj - 1] >= 0))) ||
                    (trA.exons[isj + 1][EX_L] < P.alignSJDBoverhangMin &&
                     (isj == trA.nExons - 2 || trA.canonSJ[isj + 1] == -3 ||
                      (trA.sjAnnot[isj + 1] == 0 && trA.canonSJ[isj + 1] >= 0))))
                    return;
            } else { // Novel junction.
                if (trA.exons[isj][EX_L] < P.alignSJoverhangMin + trA.shiftSJ[isj][0] ||
                    trA.exons[isj + 1][EX_L] < P.alignSJoverhangMin + trA.shiftSJ[isj][1])
                    return;
            }
        }
    }
    if (trA.nExons > 1 && trA.sjAnnot[trA.nExons - 2] == 1 &&
        trA.exons[trA.nExons - 1][EX_L] < P.alignSJDBoverhangMin)
        return; // Enforce the final annotated overhang.

    // Check strand consistency across splice junctions.
    uint sjN = 0;
    trA.intronMotifs[0] = 0;
    trA.intronMotifs[1] = 0;
    trA.intronMotifs[2] = 0;
    trA.sjYes = false;
    for (uint iex = 0; iex < trA.nExons - 1; iex++) {
        if (trA.canonSJ[iex] >= 0) {
            sjN++;
            trA.intronMotifs[trA.sjStr[iex]]++;
            trA.sjYes = true;
        }
    }

    if (trA.intronMotifs[1] > 0 && trA.intronMotifs[2] == 0)
        trA.sjMotifStrand = 1;
    else if (trA.intronMotifs[1] == 0 && trA.intronMotifs[2] > 0)
        trA.sjMotifStrand = 2;
    else
        trA.sjMotifStrand = 0;

    if (trA.intronMotifs[1] > 0 && trA.intronMotifs[2] > 0 &&
        P.outFilterIntronStrands == "RemoveInconsistentStrands")
        return;

    if (sjN > 0 && trA.sjMotifStrand == 0 &&
        P.outSAMstrandField.type == 1) { // The requested strand tag requires a resolved strand.
        return;
    }

    if (P.outFilterIntronMotifs == "None") { // Accept every motif.

    } else if (P.outFilterIntronMotifs == "RemoveNoncanonical") {
        for (uint iex = 0; iex < trA.nExons - 1; iex++) {
            if (trA.canonSJ[iex] == 0) return;
        }
    } else if (P.outFilterIntronMotifs == "RemoveNoncanonicalUnannotated") {
        for (uint iex = 0; iex < trA.nExons - 1; iex++) {
            if (trA.canonSJ[iex] == 0 && trA.sjAnnot[iex] == 0) return;
        }
    } else {
        std::ostringstream errOut;
        errOut << "EXITING because of FATAL INPUT error: unrecognized value of --outFilterIntronMotifs="
               << P.outFilterIntronMotifs << "\n";
        errOut << "SOLUTION: re-run STAR with --outFilterIntronMotifs = None -OR- RemoveNoncanonical "
                  "-OR- RemoveNoncanonicalUnannotated\n";
        throw std::invalid_argument(errOut.str());
    }

    { // Check mapped length separately for each mate.
        uint nsj = 0, exl = 0;
        for (uint iex = 0; iex < trA.nExons; iex++) { //
            exl += trA.exons[iex][EX_L];
            if (iex == trA.nExons - 1 || trA.canonSJ[iex] == -3) { // Evaluate the completed mate.
                if (nsj > 0 && (exl < P.alignSplicedMateMapLmin ||
                                exl < (uint)(P.alignSplicedMateMapLminOverLmate *
                                             RA->readLength[trA.exons[iex][EX_iFrag]]))) {
                    return; // The spliced mate falls below its length threshold.
                }
                exl = 0;
                nsj = 0;
            } else if (trA.canonSJ[iex] >= 0) {
                nsj++;
            }
        }
    }

    if (P.novel && P.novel->ready) {
        for (uint iex = 0; iex < trA.nExons - 1; iex++) {
            if (trA.canonSJ[iex] >= 0 && trA.sjAnnot[iex] == 0) {
                uint jS = trA.exons[iex][EX_G] + trA.exons[iex][EX_L];
                if (!P.novel->allows(jS, trA.exons[iex + 1][EX_G])) return;
            }
        }
    }

    if (trA.exons[0][EX_iFrag] !=
        trA.exons[trA.nExons - 1][EX_iFrag]) { // Check mate geometry and splice consistency.
        if (trA.exons[trA.nExons - 1][EX_G] + trA.exons[trA.nExons - 1][EX_L] <= trA.exons[0][EX_G])
            return; // Require a positive insert span.
        uint iexM2 = trA.nExons;
        for (uint iex = 0; iex < trA.nExons - 1; iex++) {
            if (trA.canonSJ[iex] == -3) {                 //
                iexM2 = iex + 1;
                break;
            }
        }

        if (trA.exons[iexM2 - 1][EX_G] + trA.exons[iexM2 - 1][EX_L] >
            trA.exons[iexM2][EX_G]) {

            if (trA.exons[0][EX_G] >
                trA.exons[iexM2][EX_G] + trA.exons[0][EX_R] + P.alignEndsProtrude.nBasesMax)
                return;
            if (trA.exons[iexM2 - 1][EX_G] + trA.exons[iexM2 - 1][EX_L] >
                trA.exons[trA.nExons - 1][EX_G] + Lread - trA.exons[trA.nExons - 1][EX_R] +
                    P.alignEndsProtrude.nBasesMax)
                return;

            // Compare splice boundaries within the shared genomic span.
            uint iex1 = 1, iex2 = iexM2 + 1;
            for (; iex1 < iexM2; iex1++) {   // Locate the first junction in the overlap.
                if (trA.exons[iex1][EX_G] >= trA.exons[iex2 - 1][EX_G] + trA.exons[iex2 - 1][EX_L]) break;
            }
            while (iex1 < iexM2 && iex2 < trA.nExons) {
                if (trA.canonSJ[iex1 - 1] < 0) {
                    iex1++;
                    continue;
                }
                if (trA.canonSJ[iex2 - 1] < 0) {
                    iex2++;
                    continue;
                }

                if ((trA.exons[iex1][EX_G] != trA.exons[iex2][EX_G]) ||
                    ((trA.exons[iex1 - 1][EX_G] + trA.exons[iex1 - 1][EX_L]) !=
                     (trA.exons[iex2 - 1][EX_G] + trA.exons[iex2 - 1][EX_L]))) {
                    return; // Overlapping mates disagree on a splice boundary.
                }
                iex1++;
                iex2++;

            }
        }
    }

    if (P.scoreGenomicLengthLog2scale != 0) { // Apply the span score adjustment.
        Score += int(std::ceil(std::log2((double)(trA.exons[trA.nExons - 1][EX_G] +
                                                  trA.exons[trA.nExons - 1][EX_L] - trA.exons[0][EX_G])) *
                                   P.scoreGenomicLengthLog2scale -
                               0.5));
        Score = std::max(0, Score);
    }

    trA.roStart = (trA.roStr == 0) ? trA.rStart : Lread - trA.rStart - trA.rLength;
    trA.maxScore = Score;

    if (trA.exons[0][EX_iFrag] == trA.exons[trA.nExons - 1][EX_iFrag]) {
        trA.iFrag = trA.exons[0][EX_iFrag];
        RA->maxScoreMate[trA.iFrag] = std::max(RA->maxScoreMate[trA.iFrag], Score);
    } else {
        trA.iFrag = -1;
    }

    if (Score + P.outFilterMultimapScoreRange >= wTr[0]->maxScore ||
        (trA.iFrag >= 0 && Score + P.outFilterMultimapScoreRange >= RA->maxScoreMate[trA.iFrag]) ||
        P.pCh.segmentMin > 0)
        retainTranscript(trA, wTr, *nWinTr, P.alignTranscriptsPerWindowNmax);
}
} // namespace

// Explore paths containing the current seed first, then continue with the original path. A path
// with zero anchors must take the last required anchor. At each leaf, extend the transcript, check
// splice and mate constraints and retain results in score order.
void stitchWindowAligns(uint iA, uint nA, int Score, uint tR2, uint tG2, Transcript trA, uint Lread,
                        uiWA* WA, const char* R, const Genome& mapGen, Parameters& P, Transcript** wTr,
                        uint* nWinTr, ReadAlign* RA) {

    if (iA >= nA) {
        if (tR2 != 0) finishTranscript(Score, tR2, tG2, trA, Lread, R, mapGen, P, wTr, nWinTr, RA);
        return;
    }

    // STAR's same-fragment stitch rejects a B piece fully covered in either
    // coordinate before changing the transcript. Check that condition before
    // copying the (large) transcript into the include branch.
    const bool covered = trA.nExons > 0 && WA[iA][WA_Length] > 0 &&
                         trA.exons[trA.nExons - 1][EX_iFrag] == WA[iA][WA_iFrag] &&
                         (WA[iA][WA_rStart] + WA[iA][WA_Length] - 1 <= tR2 ||
                          WA[iA][WA_gStart] + WA[iA][WA_Length] - 1 <= tG2);
    if (!covered) {
        int dScore = 0;
        Transcript trAi = trA;
        if (trA.nExons > 0) {

            dScore = stitchAlignToTranscript(tR2, tG2, WA[iA][WA_rStart], WA[iA][WA_gStart],
                                             WA[iA][WA_Length], WA[iA][WA_iFrag], WA[iA][WA_sjA], P, R,
                                             mapGen, &trAi, RA->outFilterMismatchNmaxTotal);

        } else { // Start a new transcript with this seed.
            trAi.exons[0][EX_R] = trAi.rStart = WA[iA][WA_rStart];
            trAi.exons[0][EX_G] = trAi.gStart = WA[iA][WA_gStart];
            trAi.exons[0][EX_L] = WA[iA][WA_Length];
            trAi.exons[0][EX_iFrag] = WA[iA][WA_iFrag];
            trAi.exons[0][EX_sjA] = WA[iA][WA_sjA];

            trAi.nExons = 1;

            for (uint ii = 0; ii < WA[iA][WA_Length]; ii++)
                dScore += scoreMatch;

            trAi.nMatch = WA[iA][WA_Length];
        }

        if (dScore > -1000000) { // Continue with the extended transcript.

            if (WA[iA][WA_Nrep] == 1) trAi.nUnique++;
            if (WA[iA][WA_Anchor] > 0) trAi.nAnchor++;

            stitchWindowAligns(iA + 1, nA, Score + dScore, WA[iA][WA_rStart] + WA[iA][WA_Length] - 1,
                               WA[iA][WA_gStart] + WA[iA][WA_Length] - 1, trAi, Lread, WA, R, mapGen, P,
                               wTr, nWinTr, RA);
        }
    }

    if (WA[iA][WA_Anchor] != 2 || trA.nAnchor > 0) {
        stitchWindowAligns(iA + 1, nA, Score, tR2, tG2, trA, Lread, WA, R, mapGen, P, wTr, nWinTr, RA);
    }
    return;
}

} // namespace krinon::star2711b::stitch_detail
