/*
 *  Copyright (c) 2026 The WebRTC project authors. All Rights Reserved.
 *
 *  Use of this source code is governed by a BSD-style license
 *  that can be found in the LICENSE file in the root of the source
 *  tree. An additional intellectual property rights grant can be found
 *  in the file PATENTS.  All contributing project authors may
 *  be found in the AUTHORS file in the root of the source tree.
 */

/*
 * The core AEC algorithm, HiFi4 version of speed-critical functions.
 *
 * Two bins are handled at a time. The core has four alignment registers, so
 * that is the limit for the unaligned streams in a loop. Bin PART_LEN, the
 * last one, is done on its own.
 */

#include <string.h>

#include <xtensa/tie/xt_hifi4.h>
#include <xtensa/tie/xt_FP.h>

#include "webrtc/common_audio/signal_processing/include/signal_processing_library.h"
#include "webrtc/modules/audio_processing/aec/aec_common.h"
#include "webrtc/modules/audio_processing/aec/aec_core_internal.h"
#include "webrtc/modules/audio_processing/aec/aec_rdft.h"

#define ALIGN8 __attribute__((aligned(8)))

// First bin of partition |i| in the far end buffer.
__inline static int FarPos(const AecCore* aec, int i) {
  int block = i + aec->xfBufBlockPos;
  if (block >= aec->num_partitions) {
    block -= aec->num_partitions;
  }
  return block * PART_LEN1;
}

static void FilterFarHIFI4(AecCore* aec, float yf[2][PART_LEN1]) {
  float re[PART_LEN1 + 1] ALIGN8;
  float im[PART_LEN1 + 1] ALIGN8;
  int i, j;

  memset(re, 0, sizeof(re));
  memset(im, 0, sizeof(im));
  for (i = 0; i < aec->num_partitions; i++) {
    const int x_pos = FarPos(aec, i);
    const int pos = i * PART_LEN1;
    const xtfloatx2* xr = (const xtfloatx2*)&aec->xfBuf[0][x_pos];
    const xtfloatx2* xi = (const xtfloatx2*)&aec->xfBuf[1][x_pos];
    const xtfloatx2* wr = (const xtfloatx2*)&aec->wfBuf[0][pos];
    const xtfloatx2* wi = (const xtfloatx2*)&aec->wfBuf[1][pos];
    ae_valign axr = XT_LASX2PP(xr), axi = XT_LASX2PP(xi);
    ae_valign awr = XT_LASX2PP(wr), awi = XT_LASX2PP(wi);
    xtfloatx2* __restrict r = (xtfloatx2*)re;
    xtfloatx2* __restrict m = (xtfloatx2*)im;

    for (j = 0; j < PART_LEN / 2; j++) {
      xtfloatx2 a, b, c, d, yr = r[j], yi = m[j];
      XT_LASX2IP(a, axr, xr);
      XT_LASX2IP(b, axi, xi);
      XT_LASX2IP(c, awr, wr);
      XT_LASX2IP(d, awi, wi);
      XT_MADD_SX2(yr, a, c);
      XT_MSUB_SX2(yr, b, d);
      XT_MADD_SX2(yi, a, d);
      XT_MADD_SX2(yi, b, c);
      r[j] = yr;
      m[j] = yi;
    }
    {
      const float a = aec->xfBuf[0][x_pos + PART_LEN];
      const float b = aec->xfBuf[1][x_pos + PART_LEN];
      const float c = aec->wfBuf[0][pos + PART_LEN];
      const float d = aec->wfBuf[1][pos + PART_LEN];
      re[PART_LEN] += a * c - b * d;
      im[PART_LEN] += a * d + b * c;
    }
  }
  for (j = 0; j < PART_LEN1; j++) {
    yf[0][j] += re[j];
    yf[1][j] += im[j];
  }
}

// v[] *= gain[], gain[] is aligned and has room for a whole number of pairs.
__inline static void MultiplyBins(float* v, const float* gain) {
  const xtfloatx2* in = (const xtfloatx2*)v;
  const xtfloatx2* g = (const xtfloatx2*)gain;
  xtfloatx2* out = (xtfloatx2*)v;
  ae_valign ai = XT_LASX2PP(in), ao = AE_ZALIGN64();
  xtfloatx2 a;
  int i;

  for (i = 0; i < PART_LEN / 2; i++) {
    XT_LASX2IP(a, ai, in);
    XT_SASX2IP(a * g[i], ao, out);
  }
  XT_SASX2POSFP(ao, out);
  v[PART_LEN] *= gain[PART_LEN];
}

// The gain for the error in ScaleErrorSignal():
// mu / power, or less where that would exceed the threshold.
__inline static xtfloatx2 ErrorGain(xtfloatx2 re, xtfloatx2 im,
                                    xtfloatx2 power, xtfloatx2 mu,
                                    xtfloatx2 threshold) {
  const xtfloatx2 tiny = 1e-10f;
  const xtfloatx2 one = 1.f;
  const xtfloatx2 inv = XT_RECIP_SX2(power + tiny);
  xtfloatx2 abs_ef = re * re;

  XT_MADD_SX2(abs_ef, im, im);
  abs_ef = XT_SQRT_SX2(abs_ef) * inv;
  return inv * mu * XT_MIN_SX2(one, threshold * XT_RECIP_SX2(abs_ef + tiny));
}

static void ScaleErrorSignalHIFI4(AecCore* aec, float ef[2][PART_LEN1]) {
  const xtfloatx2 mu =
      aec->extended_filter_enabled ? kExtendedMu : aec->normal_mu;
  const xtfloatx2 threshold = aec->extended_filter_enabled
                                  ? kExtendedErrorThreshold
                                  : aec->normal_error_threshold;
  float gain[PART_LEN1 + 1] ALIGN8;
  xtfloatx2* g = (xtfloatx2*)gain;
  const xtfloatx2* er = (const xtfloatx2*)ef[0];
  const xtfloatx2* ei = (const xtfloatx2*)ef[1];
  const xtfloatx2* xp = (const xtfloatx2*)aec->xPow;
  ae_valign ar = XT_LASX2PP(er), ai = XT_LASX2PP(ei), ap = XT_LASX2PP(xp);
  int i;

  for (i = 0; i < PART_LEN / 2; i++) {
    xtfloatx2 a, b, p;
    XT_LASX2IP(a, ar, er);
    XT_LASX2IP(b, ai, ei);
    XT_LASX2IP(p, ap, xp);
    g[i] = ErrorGain(a, b, p, mu, threshold);
  }
  g[i] = ErrorGain(ef[0][PART_LEN], ef[1][PART_LEN], aec->xPow[PART_LEN], mu,
                   threshold);
  MultiplyBins(ef[0], gain);
  MultiplyBins(ef[1], gain);
}

// w += a * b + sign * c * d, for the real or imaginary part of the gradient.
__inline static void AddGradient(float* w, const float* a, const float* b,
                                 const float* c, const float* d,
                                 const float sign) {
  const xtfloatx2* pa = (const xtfloatx2*)a;
  const xtfloatx2* pb = (const xtfloatx2*)b;  // aligned
  const xtfloatx2* pc = (const xtfloatx2*)c;
  const xtfloatx2* pd = (const xtfloatx2*)d;  // aligned
  const xtfloatx2* in = (const xtfloatx2*)w;
  xtfloatx2* out = (xtfloatx2*)w;
  ae_valign aa = XT_LASX2PP(pa), ac = XT_LASX2PP(pc), ai = XT_LASX2PP(in);
  ae_valign ao = AE_ZALIGN64();
  const xtfloatx2 s = sign;
  int j;

  for (j = 0; j < PART_LEN / 2; j++) {
    xtfloatx2 x, y, v;
    XT_LASX2IP(x, aa, pa);
    XT_LASX2IP(y, ac, pc);
    XT_LASX2IP(v, ai, in);
    XT_MADD_SX2(v, x, pb[j]);
    XT_MADD_SX2(v, y, pd[j] * s);
    XT_SASX2IP(v, ao, out);
  }
  XT_SASX2POSFP(ao, out);
  w[PART_LEN] += a[PART_LEN] * b[PART_LEN] + sign * c[PART_LEN] * d[PART_LEN];
}

// Limit a partition of the filter to PART_LEN taps in the time domain.
static void ConstrainPartition(float* wr, float* wi, float* fft) {
  const float scale = 2.0f / PART_LEN2;
  int j;

  fft[0] = wr[0];
  fft[1] = wr[PART_LEN];
  for (j = 1; j < PART_LEN; j++) {
    fft[2 * j] = wr[j];
    fft[2 * j + 1] = wi[j];
  }
  aec_rdft_inverse_128(fft);
  for (j = 0; j < PART_LEN; j++) {
    fft[j] *= scale;
  }
  memset(fft + PART_LEN, 0, sizeof(float) * PART_LEN);
  aec_rdft_forward_128(fft);
  wr[0] = fft[0];
  wr[PART_LEN] = fft[1];
  for (j = 1; j < PART_LEN; j++) {
    wr[j] = fft[2 * j];
    wi[j] = fft[2 * j + 1];
  }
}

// Unlike the C version this one constrains the filter and not the gradient
// when all partitions are constrained. The two are the same as long as the
// filter was constrained before, and it starts from zero.
static void FilterAdaptationHIFI4(AecCore* aec, float* fft,
                                  float ef[2][PART_LEN1]) {
  float er[PART_LEN1 + 1] ALIGN8;
  float ei[PART_LEN1 + 1] ALIGN8;
  const int np = aec->num_partitions;
  const int k = aec->constrain_per_block < np ? aec->constrain_per_block : np;
  const int first = aec->constrainIdx;
  int i;

  aec->constrainIdx = (first + k) % np;
  memcpy(er, ef[0], sizeof(ef[0]));
  memcpy(ei, ef[1], sizeof(ef[1]));
  for (i = 0; i < np; i++) {
    const float* xr = &aec->xfBuf[0][FarPos(aec, i)];
    const float* xi = &aec->xfBuf[1][FarPos(aec, i)];
    float* wr = &aec->wfBuf[0][i * PART_LEN1];
    float* wi = &aec->wfBuf[1][i * PART_LEN1];

    AddGradient(wr, xr, er, xi, ei, 1.f);
    AddGradient(wi, xr, ei, xi, er, -1.f);
    if ((i - first + np) % np < k) {
      ConstrainPartition(wr, wi, fft);
    }
  }
}

// x^y for x in 0..1 and y > 0, at most 3e-5 off.
__inline static xtfloatx2 PowSX2(xtfloatx2 x, xtfloatx2 y) {
  const ae_int32x2 bias = 127;
  const ae_int32x2 mantissa = 0x007fffff;
  const ae_int32x2 one = 0x3f800000;
  ae_int32x2 bits, e;
  xtfloatx2 z, p, n;

  // log2(x) = exponent + polynomial of the mantissa
  x = XT_MAX_SX2(x, (xtfloatx2)1e-30f);
  bits = AE_MOVINT32X2_FROMXTFLOATX2(x);
  e = AE_SUB32(AE_SRAI32(bits, 23), bias);
  z = AE_MOVXTFLOATX2_FROMINT32X2(AE_OR32(AE_AND32(bits, mantissa), one));
  z = z - (xtfloatx2)1.f;
  p = -0.193516525f;
  XT_MADD_SX2(p, z, (xtfloatx2)0.0452682926f);
  n = 0.41524556f;
  XT_MADD_SX2(n, z, p);
  p = -0.708865218f;
  XT_MADD_SX2(p, z, n);
  n = 1.4418799f;
  XT_MADD_SX2(n, z, p);
  p = XT_FLOAT_SX2(e, 0);
  XT_MADD_SX2(p, z, n);

  // 2^(y * log2(x)) = 2^integer * polynomial of the fraction
  p = XT_MAX_SX2(p * y, (xtfloatx2)-126.f);
  n = XT_FIFLOOR_SX2(p);
  z = p - n;
  p = 0.0558632827f;
  XT_MADD_SX2(p, z, (xtfloatx2)0.00894621467f + z * (xtfloatx2)0.00189510729f);
  x = 0.24014077f;
  XT_MADD_SX2(x, z, p);
  p = 0.69315462f;
  XT_MADD_SX2(p, z, x);
  x = 1.f;
  XT_MADD_SX2(x, z, p);
  bits = AE_SLAI32(AE_ADD32(XT_TRUNC_SX2(n, 0), bias), 23);
  return x * AE_MOVXTFLOATX2_FROMINT32X2(bits);
}

static void OverdriveAndSuppressHIFI4(AecCore* aec, float hNl[PART_LEN1],
                                      const float hNlFb,
                                      float efw[2][PART_LEN1]) {
  float gain[PART_LEN1 + 1] ALIGN8;
  xtfloatx2* g = (xtfloatx2*)gain;
  const xtfloatx2* weight = (const xtfloatx2*)WebRtcAec_weightCurve;
  const xtfloatx2* curve = (const xtfloatx2*)WebRtcAec_overDriveCurve;
  const xtfloatx2 fb = hNlFb;
  const xtfloatx2 overdrive = aec->overDriveSm;
  const xtfloatx2 strength = aec->nlp_strength_pct / 100.0f;
  const xtfloatx2 one = 1.f;
  int i;

  memcpy(gain, hNl, sizeof(float) * PART_LEN1);
  gain[PART_LEN1] = 0.f;
  for (i = 0; i < PART_LEN / 2; i++) {
    xtfloatx2 h = g[i];
    // Weight subbands, only where the gain is above |hNlFb|.
    h = h + weight[i] * XT_MIN_SX2(fb - h, (xtfloatx2)0.f);
    h = PowSX2(h, overdrive * curve[i]);
    // Weaker suppression: 1 - w * (1 - gain).
    g[i] = one - strength * (one - h);
  }
  // The curves have an odd number of values.
  {
    xtfloatx2 h = g[i];
    h = h + (xtfloatx2)WebRtcAec_weightCurve[PART_LEN] *
            XT_MIN_SX2(fb - h, (xtfloatx2)0.f);
    h = PowSX2(h, overdrive * (xtfloatx2)WebRtcAec_overDriveCurve[PART_LEN]);
    g[i] = one - strength * (one - h);
  }
  memcpy(hNl, gain, sizeof(float) * PART_LEN1);

  // Suppress the error signal. Ooura fft returns incorrect sign on imaginary
  // component, it matters because comfort noise is added next.
  MultiplyBins(efw[0], gain);
  for (i = 0; i <= PART_LEN / 2; i++) {
    g[i] = XT_NEG_SX2(g[i]);
  }
  MultiplyBins(efw[1], gain);
}

// v[] += a[], a[] is aligned.
__inline static void AddBins(float* v, const xtfloatx2* a) {
  const xtfloatx2* in = (const xtfloatx2*)v;
  xtfloatx2* out = (xtfloatx2*)v;
  ae_valign ai = XT_LASX2PP(in), ao = AE_ZALIGN64();
  xtfloatx2 b;
  int i;

  for (i = 0; i < PART_LEN / 2; i++) {
    XT_LASX2IP(b, ai, in);
    XT_SASX2IP(b + a[i], ao, out);
  }
  XT_SASX2POSFP(ao, out);
}

// The C version, used if there are high bands.
static WebRtcAecComfortNoise ComfortNoiseC;

static void ComfortNoiseHIFI4(AecCore* aec, float efw[2][PART_LEN1],
                              complex_t* comfortNoiseHband,
                              const float* noisePow, const float* lambda) {
  int16_t rand[PART_LEN] ALIGN8;
  float phase[PART_LEN] ALIGN8;
  xtfloatx2 re[PART_LEN / 2], im[PART_LEN / 2];
  const xtfloatx2* u = (const xtfloatx2*)phase;
  // Bin 0 gets no noise.
  const xtfloatx2* pn = (const xtfloatx2*)(noisePow + 1);
  const xtfloatx2* pl = (const xtfloatx2*)(lambda + 1);
  ae_valign an = XT_LASX2PP(pn), al = XT_LASX2PP(pl);
  int i;

  if (aec->num_bands > 1) {
    ComfortNoiseC(aec, efw, comfortNoiseHband, noisePow, lambda);
    return;
  }

  // A random phase of pi * u, u = -1..1.
  WebRtcSpl_RandUArray(rand, PART_LEN, &aec->seed);
  for (i = 0; i < PART_LEN; i++) {
    phase[i] = rand[i] * (1.f / 16384) - 1.f;
  }
  for (i = 0; i < PART_LEN / 2; i++) {
    xtfloatx2 n, l, u2 = u[i] * u[i];
    xtfloatx2 weight = 1.f, c, s, p;
    XT_LASX2IP(n, an, pn);
    XT_LASX2IP(l, al, pl);
    // Fill up what the suppression took away from the background noise.
    XT_MSUB_SX2(weight, l, l);
    n = XT_SQRT_SX2(n * XT_MAX_SX2(weight, (xtfloatx2)0.f));
    // cos(pi * u) and sin(pi * u), at most 1e-4 off
    c = -1.29217106f;
    XT_MADD_SX2(c, u2, (xtfloatx2)0.180877364f);
    p = 4.04463056f;
    XT_MADD_SX2(p, u2, c);
    c = -4.93319636f;
    XT_MADD_SX2(c, u2, p);
    p = 0.999971025f;
    XT_MADD_SX2(p, u2, c);
    s = -0.583393622f;
    XT_MADD_SX2(s, u2, (xtfloatx2)0.06477525f);
    c = 2.54374556f;
    XT_MADD_SX2(c, u2, s);
    s = -5.16665433f;
    XT_MADD_SX2(s, u2, c);
    c = 3.14154414f;
    XT_MADD_SX2(c, u2, s);
    re[i] = XT_NEG_SX2(n * p);
    im[i] = n * u[i] * c;
  }
  ((float*)im)[PART_LEN - 1] = 0.f;
  AddBins(efw[0] + 1, re);
  AddBins(efw[1] + 1, im);
}

void WebRtcAec_InitAec_HIFI4(void) {
  WebRtcAec_FilterFar = FilterFarHIFI4;
  WebRtcAec_ScaleErrorSignal = ScaleErrorSignalHIFI4;
  WebRtcAec_FilterAdaptation = FilterAdaptationHIFI4;
  WebRtcAec_OverdriveAndSuppress = OverdriveAndSuppressHIFI4;
  ComfortNoiseC = WebRtcAec_ComfortNoise;
  WebRtcAec_ComfortNoise = ComfortNoiseHIFI4;
}
