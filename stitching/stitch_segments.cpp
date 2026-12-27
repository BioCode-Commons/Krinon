#include "stitch_detail.hpp"

#include <algorithm>

// Algorithm from STAR 2.7.11b/source/stitchAlignToTranscript.cpp. Preserve branch order, score
// arithmetic and tie handling.
namespace krinon::star2711b::stitch_detail {

// Join seed B to transcript A using inclusive read and genome ends. Score annotated junctions
// first, then same-mate gaps and mate transitions. Values below -1000000 identify failed joins.
intScore stitchAlignToTranscript(uint rAend, uint gAend, uint rBstart, uint gBstart, uint L, uint iFragB,
                                 uint sjAB, Parameters& P, const char* R, const Genome& mapGen,
                                 Transcript* trA, const uint outFilterMismatchNmaxTotal) {

    if (trA->nExons >= MAX_N_EXONS) return -1000010;

    const char* G = mapGen.G;
    int Score = 0;

    if (sjAB != ((uint)-1) && trA->exons[trA->nExons - 1][EX_sjA] == sjAB &&
        trA->exons[trA->nExons - 1][EX_iFrag] == iFragB && rBstart == rAend + 1 &&
        gAend + 1 < gBstart) { // Consecutive read pieces span a known junction.

        if (mapGen.sjdbMotif[sjAB] == 0 &&
            (L <= mapGen.sjdbShiftRight[sjAB] ||
             trA->exons[trA->nExons - 1][EX_L] <= mapGen.sjdbShiftLeft[sjAB])) {
            return -1000006; // A repeat shift consumes an entire flank.
        }
        trA->exons[trA->nExons][EX_L] = L;
        trA->exons[trA->nExons][EX_R] = rBstart;
        trA->exons[trA->nExons][EX_G] = gBstart;
        trA->canonSJ[trA->nExons - 1] = mapGen.sjdbMotif[sjAB];
        trA->shiftSJ[trA->nExons - 1][0] = mapGen.sjdbShiftLeft[sjAB];
        trA->shiftSJ[trA->nExons - 1][1] = mapGen.sjdbShiftRight[sjAB];
        trA->sjAnnot[trA->nExons - 1] = 1;
        trA->sjStr[trA->nExons - 1] = mapGen.sjdbStrand[sjAB];
        trA->nExons++;
        trA->nMatch += L;
        for (uint ii = rBstart; ii < rBstart + L; ii++)
            Score += scoreMatch;
        Score += P.pGe.sjdbScore;
    } else {
        trA->sjAnnot[trA->nExons - 1] = 0;
        trA->sjStr[trA->nExons - 1] = 0;

        if (trA->exons[trA->nExons - 1][EX_iFrag] == iFragB) { // Same mate.
            uint gBend = gBstart + L - 1;
            uint rBend = rBstart + L - 1;

            // A new seed must extend the transcript in both coordinate systems.
            if (rBend <= rAend) {
                return -1000001;
            }
            if (gBend <= gAend && trA->exons[trA->nExons - 1][EX_iFrag] == iFragB) {
                return -1000002;
            }

            // Trim the part of B already covered by A.
            if (rBstart <= rAend) {
                gBstart += rAend - rBstart + 1;
                rBstart = rAend + 1;
                L = rBend - rBstart + 1;
            }

            for (uint ii = rBstart; ii <= rBend; ii++)
                Score += scoreMatch;

            int gGap = gBstart - gAend - 1; // Negative for genomic overlap.
            int rGap = rBstart - rAend - 1; // Trimming leaves rGap >= 0.

            uint nMatch = L;
            uint nMM = 0;
            uint Del = 0, Ins = 0;
            uint nIns = 0, nDel = 0;
            int jR = 0;     // Split offset in read coordinates relative to the end of A.
            int jCan = 999; // Motif sentinel for collinear seeds.
            uint gBstart1 = gBstart - rGap -
                            1; // Last intron base at split offset zero.

            // Compare the read and genome gaps to choose the transition.
            if (gGap == 0 && rGap == 0) {
                // Both gaps are zero. The seed score already covers this case.
            } else if (gGap > 0 && rGap > 0 && rGap == gGap) {

                for (int ii = 1; ii <= rGap; ii++) {
                    if (G[gAend + ii] < 4 && R[rAend + ii] < 4) {
                        if (R[rAend + ii] == G[gAend + ii]) {
                            Score += scoreMatch;
                            nMatch++;
                        } else {
                            Score -= scoreMatch;
                            nMM++;
                        }
                    }
                }

            } else if (gGap > rGap) {

                nDel = 1;
                Del = gGap - rGap;

                if (Del > P.alignIntronMax && P.alignIntronMax > 0) {
                    return -1000003; // Gap exceeds the configured maximum.
                }

                int Score1 = 0;
                int jR1 = 1;
                do {         // Scan left while the motif bonus can offset mismatches.
                    jR1--;
                    if (R[rAend + jR1] != G[gBstart1 + jR1] && G[gBstart1 + jR1] < 4 &&
                        R[rAend + jR1] == G[gAend + jR1])
                        Score1 -= scoreMatch;
                } while (Score1 + P.scoreStitchSJshift >= 0 &&
                         int(trA->exons[trA->nExons - 1][EX_L]) + jR1 > 1);

                int maxScore2 = -999999;
                Score1 = 0;
                int jPen = 0;
                do { // Scan right to select the highest-scoring split.
                    if (R[rAend + jR1] == G[gAend + jR1] && R[rAend + jR1] != G[gBstart1 + jR1])
                        Score1 += scoreMatch;
                    if (R[rAend + jR1] != G[gAend + jR1] && R[rAend + jR1] == G[gBstart1 + jR1])
                        Score1 -= scoreMatch;

                    int jCan1 = -1;
                    int jPen1 = 0;
                    int Score2 = Score1;

                    if (Del >= P.alignIntronMin) { // Test splice motifs at intron length.
                        if (G[gAend + jR1 + 1] == 2 && G[gAend + jR1 + 2] == 3 &&
                            G[gBstart1 + jR1 - 1] == 0 && G[gBstart1 + jR1] == 2) { // GTAG
                            jCan1 = 1;
                        } else if (G[gAend + jR1 + 1] == 1 && G[gAend + jR1 + 2] == 3 &&
                                   G[gBstart1 + jR1 - 1] == 0 && G[gBstart1 + jR1] == 1) { // CTAC
                            jCan1 = 2;
                        } else if (G[gAend + jR1 + 1] == 2 && G[gAend + jR1 + 2] == 1 &&
                                   G[gBstart1 + jR1 - 1] == 0 && G[gBstart1 + jR1] == 2) { // GCAG
                            jCan1 = 3;
                            jPen1 = P.scoreGapGCAG;
                        } else if (G[gAend + jR1 + 1] == 1 && G[gAend + jR1 + 2] == 3 &&
                                   G[gBstart1 + jR1 - 1] == 2 && G[gBstart1 + jR1] == 1) { // CTGC
                            jCan1 = 4;
                            jPen1 = P.scoreGapGCAG;
                        } else if (G[gAend + jR1 + 1] == 0 && G[gAend + jR1 + 2] == 3 &&
                                   G[gBstart1 + jR1 - 1] == 0 && G[gBstart1 + jR1] == 1) { // ATAC
                            jCan1 = 5;
                            jPen1 = P.scoreGapATAC;
                        } else if (G[gAend + jR1 + 1] == 2 && G[gAend + jR1 + 2] == 3 &&
                                   G[gBstart1 + jR1 - 1] == 0 && G[gBstart1 + jR1] == 3) { // GTAT
                            jCan1 = 6;
                            jPen1 = P.scoreGapATAC;
                        } else {
                            jCan1 = 0;
                            jPen1 = P.scoreGapNoncan;
                        }

                        Score2 += jPen1;
                    }

                    if (maxScore2 < Score2) { // Strict comparison keeps the first best junction.
                        maxScore2 = Score2;
                        jR = jR1; // Offset of the last donor base.
                        jCan = jCan1;
                        jPen = jPen1;
                    }
                    jR1++;
                } while (jR1 < int(rBend) - int(rAend));

                // Count equivalent split positions in the repeat on both sides.
                uint jjL = 0, jjR = 0;
                while (gAend + jR >= jjL && G[gAend - jjL + jR] == G[gBstart1 - jjL + jR] &&
                       G[gAend - jjL + jR] < 4 && jjL <= MAX_SJ_REPEAT_SEARCH) {
                    jjL++;
                }

                while (gAend + jjR + jR + 1 < mapGen.nGenome &&
                       G[gAend + jjR + jR + 1] == G[gBstart1 + jjR + jR + 1] &&
                       G[gAend + jjR + jR + 1] < 4 && jjR <= MAX_SJ_REPEAT_SEARCH) {
                    jjR++;
                }

                if (jCan <= 0) { // Left-align deletions and noncanonical junctions.
                    jR -= jjL;
                    if (int(trA->exons[trA->nExons - 1][EX_L]) + jR < 1) return -1000005;
                    jjR += jjL;
                    jjL = 0;
                }

                for (int ii = std::min(1, jR + 1); ii <= std::max(rGap, jR);
                     ii++) { // Score donor and acceptor bases.
                    uint g1 = (ii <= jR) ? (gAend + ii) : (gBstart1 + ii);
                    if (G[g1] < 4 && R[rAend + ii] < 4) {
                        if (R[rAend + ii] == G[g1]) {
                            if (ii >= 1 && ii <= rGap) { // Credit matches inside the gap.
                                Score += scoreMatch;
                                nMatch++;
                            }
                        } else {
                            Score -= scoreMatch;
                            nMM++;
                            if (ii < 1 || ii > rGap) { // Undo the original match credit as well.
                                Score -= scoreMatch;
                                nMatch--;
                            }
                        }
                    }
                }

                if (mapGen.sjdbN > 0) { // Look up the final intron endpoints in the annotation.
                    uint jS = gAend + jR + 1, jE = gBstart1 + jR;
                    int sjdbInd = binarySearch2(jS, jE, mapGen.sjdbStart, mapGen.sjdbEnd, mapGen.sjdbN);
                    if (sjdbInd < 0) {
                        if (Del >= P.alignIntronMin) {
                            Score += P.scoreGap + jPen;
                        } else {
                            Score += Del * P.scoreDelBase + P.scoreDelOpen;
                            jCan = -1;
                            trA->sjAnnot[trA->nExons - 1] = 0;
                        }
                    } else {
                        jCan = mapGen.sjdbMotif[sjdbInd];
                        if (mapGen.sjdbMotif[sjdbInd] == 0) { // Restore the annotated split.
                            if (L <= mapGen.sjdbShiftLeft[sjdbInd] ||
                                trA->exons[trA->nExons - 1][EX_L] <= mapGen.sjdbShiftLeft[sjdbInd]) {
                                // Both exon lengths must survive the annotation shift.
                                return -1000006;
                            }
                            jR += (int)mapGen.sjdbShiftLeft[sjdbInd];
                            if (rAend + jR >= rBend) { // A positive shift must leave part of B.
                                return -1000006;
                            }
                            jjL = mapGen.sjdbShiftLeft[sjdbInd];
                            jjR = mapGen.sjdbShiftRight[sjdbInd];
                        }
                        trA->sjAnnot[trA->nExons - 1] = 1;
                        trA->sjStr[trA->nExons - 1] = mapGen.sjdbStrand[sjdbInd];
                        Score += P.pGe.sjdbScore;
                    }
                } else {                           // Score a novel gap by its length and motif.
                    if (Del >= P.alignIntronMin) {
                        Score += P.scoreGap + jPen;
                    } else {
                        Score += Del * P.scoreDelBase + P.scoreDelOpen;
                        jCan = -1;
                        trA->sjAnnot[trA->nExons - 1] = 0;
                    }
                }

                trA->shiftSJ[trA->nExons - 1][0] = jjL;
                trA->shiftSJ[trA->nExons - 1][1] = jjR;
                trA->canonSJ[trA->nExons - 1] = jCan;

                if (trA->sjAnnot[trA->nExons - 1] == 0) { // Infer strand from the splice motif.
                    if (jCan > 0) {
                        trA->sjStr[trA->nExons - 1] = 2 - jCan % 2;
                    } else {
                        trA->sjStr[trA->nExons - 1] = 0;
                    }
                }

            } else if (rGap > gGap) { // Extra read bases imply an insertion.

                Ins = rGap - gGap;
                nIns = 1;
                if (gGap == 0) { // The insertion starts at the seed boundary.
                    jR = 0;
                } else if (gGap < 0) { // Subtract credit for overlapping bases.
                    jR = 0;
                    for (int ii = 0; ii < -gGap; ii++) {
                        Score -= scoreMatch;
                    }
                } else { // Choose the exon boundary within the gap.
                    int Score1 = 0;
                    int maxScore1 = 0;
                    for (int jR1 = 1; jR1 <= gGap; jR1++) {

                        if (G[gAend + jR1] < 4) {
                            Score1 += (R[rAend + jR1] == G[gAend + jR1]) ? scoreMatch : -scoreMatch;
                            Score1 += (R[rAend + Ins + jR1] == G[gAend + jR1]) ? -scoreMatch : +scoreMatch;
                        }

                        if (Score1 > maxScore1 ||
                            (Score1 == maxScore1 &&
                             P.alignInsertionFlush
                                 .flushRight)) { // Right flushing selects the later split on ties.
                            maxScore1 = Score1;
                            jR = jR1;
                        }
                    }
                    for (int ii = 1; ii <= gGap; ii++) {
                        uint r1 = rAend + ii + (ii <= jR ? 0 : Ins);
                        if (G[gAend + ii] < 4 && R[r1] < 4) {
                            if (R[r1] == G[gAend + ii]) {
                                Score += scoreMatch;
                                nMatch++;
                            } else {
                                Score -= scoreMatch;
                                nMM++;
                            }
                        }
                    }
                }

                if (P.alignInsertionFlush.flushRight) {
                    for (; jR < (int)rBend - (int)rAend - (int)Ins;
                         jR++) { // Right-align the insertion through the repeat.
                        if (R[rAend + jR + 1] != G[gAend + jR + 1] || G[gAend + jR + 1] == 4) {
                            break;
                        }
                    }
                    if (jR == (int)rBend - (int)rAend - (int)Ins) { // The shift consumed all of B.
                        return -1000009;
                    }
                }
                Score += Ins * P.scoreInsBase + P.scoreInsOpen;
                jCan = -2; // Insertion motif code.
            }

#ifdef COMPILE_FOR_LONG_READS
            if ((trA->nMM + nMM) <= outFilterMismatchNmaxTotal)

#else
            if ((trA->nMM + nMM) <= outFilterMismatchNmaxTotal &&
                (jCan < 0 || (jCan < 7 && nMM <= (uint)P.alignSJstitchMismatchNmax[(jCan + 1) / 2])))
#endif
            { // Apply the join after the mismatch checks pass.

                trA->nMM += nMM;
                trA->nMatch += nMatch;

                if (Del >= P.alignIntronMin) {
                    trA->nGap += nDel;
                    trA->lGap += Del;
                } else {
                    trA->nDel += nDel;
                    trA->lDel += Del;
                }

                if (Del == 0 &&
                    Ins == 0) { // Extend the current exon.
                    trA->exons[trA->nExons - 1][EX_L] += rBend - rAend;
                } else if (Del > 0) { // Adjust both sides of the deletion or intron.
                    trA->exons[trA->nExons - 1][EX_L] += jR;
                    trA->exons[trA->nExons][EX_L] = rBend - rAend - jR;
                    trA->exons[trA->nExons][EX_R] = rAend + jR + 1;
                    trA->exons[trA->nExons][EX_G] = gBstart1 + jR + 1;
                    trA->nExons++;
                } else if (Ins > 0) {
                    trA->nIns += nIns;
                    trA->lIns += Ins;
                    trA->exons[trA->nExons - 1][EX_L] += jR;
                    trA->exons[trA->nExons][EX_L] = rBend - rAend - jR - Ins;
                    trA->exons[trA->nExons][EX_R] = rAend + jR + Ins + 1;
                    trA->exons[trA->nExons][EX_G] = gAend + 1 + jR;
                    trA->canonSJ[trA->nExons - 1] = -2;
                    trA->sjAnnot[trA->nExons - 1] = 0;
                    trA->nExons++;
                }
            } else {

                return -1000007;
            }
        } else if (gBstart + trA->exons[0][EX_R] + P.alignEndsProtrude.nBasesMax >= trA->exons[0][EX_G] ||
                   trA->exons[0][EX_G] < trA->exons[0][EX_R]) { // Join the two mates.

            if (P.alignMatesGapMax > 0 && gBstart > trA->exons[trA->nExons - 1][EX_G] +
                                                        trA->exons[trA->nExons - 1][EX_L] +
                                                        P.alignMatesGapMax) {
                return -1000004; // Mate gap exceeds the configured limit.
            }

            for (uint ii = rBstart; ii < rBstart + L; ii++)
                Score += scoreMatch;

            Transcript trExtend;

            // Extend A first. Its mismatches reduce the remaining budget for B.

            trExtend.reset();
            if (extendAlign(R, G, rAend + 1, gAend + 1, 1, 1, DEF_readSeqLengthMax, trA->nMatch, trA->nMM,
                            outFilterMismatchNmaxTotal, P.outFilterMismatchNoverLmax,
                            P.alignEndsType.ext[trA->exons[trA->nExons - 1][EX_iFrag]][1], &trExtend)) {

                trA->add(&trExtend);
                Score += trExtend.maxScore;

                trA->exons[trA->nExons - 1][EX_L] += trExtend.extendL;
            }

            trA->exons[trA->nExons][EX_R] = rBstart;
            trA->exons[trA->nExons][EX_G] = gBstart;
            trA->exons[trA->nExons][EX_L] = L;
            trA->nMatch += L;

            trExtend.reset();
            // Forced extension probes the full available flank. Otherwise stop at the transcript
            // start.
            uint extlen = P.alignEndsType.ext[iFragB][1]
                              ? DEF_readSeqLengthMax
                              : gBstart - trA->exons[0][EX_G] + trA->exons[0][EX_R];
            if (extendAlign(R, G, rBstart - 1, gBstart - 1, -1, -1, extlen, trA->nMatch, trA->nMM,
                            outFilterMismatchNmaxTotal, P.outFilterMismatchNoverLmax,
                            P.alignEndsType.ext[iFragB][1], &trExtend)) {

                trA->add(&trExtend);
                Score += trExtend.maxScore;

                trA->exons[trA->nExons][EX_R] -= trExtend.extendL;
                trA->exons[trA->nExons][EX_G] -= trExtend.extendL;
                trA->exons[trA->nExons][EX_L] += trExtend.extendL;
            }

            trA->canonSJ[trA->nExons - 1] = -3; // Mark the boundary between mates.
            trA->sjAnnot[trA->nExons - 1] = 0;

            trA->nExons++;
        } else {
            return -1000008;
        }
    }

    trA->exons[trA->nExons - 1][EX_iFrag] = iFragB;
    trA->exons[trA->nExons - 1][EX_sjA] = sjAB;

    return Score;
}

} // namespace krinon::star2711b::stitch_detail
