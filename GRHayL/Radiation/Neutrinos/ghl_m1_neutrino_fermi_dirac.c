#include "ghl_m1_neutrino_fermi_dirac.h"
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>

/* Initial guesses for the Fermi-Dirac solver. The table spans
 * F2^{-1}(F2(eta_eq)/theta^3) for eta_eq in [-12, 12] and theta in [0.25, 4].
 * Outside that range the solver starts from its analytic guess. */
static const double seed_eta[] = {
  -16.158883839384707, -15.645778921192335, -15.132674002999964,  -14.619569084807592,
  -14.106464166615222, -13.59335924842285,  -13.080254330230478,  -12.567149412038107,
  -12.054044493845737, -11.540939575653365, -11.027834657460993,  -10.514729739268621,
  -10.00162482107625,  -9.4885199028838798, -8.9754149846915077,  -8.4623100664991355,
  -7.9492051483067652, -7.4361002301143948, -6.9229953119220209,  -6.4098903937296505,
  -5.8967854755372802, -5.3836805573449062, -4.8705756391525359,  -4.3574707209601655,
  -3.8443658027677934, -3.3312608845754212, -2.8181559663830509,  -2.3050510481906805,
  -1.7919461299983084, -1.2788412118059362, -0.76573629361356588, -0.25263137542119374,
  0.26047354277117662, 0.77357846096354876, 1.2866833791559174,   1.799788297348293,
  2.3128932155406652,  2.8259981337330338,  3.3391030519254059,   3.852207970117778,
  4.3653128883101466,  4.8784178065025188,  5.3915227246948945,   5.9046276428872631,
  6.4177325610796352,  6.9308374792720073,  7.4439423974643759,   7.9570473156567481,
  8.4701522338491202,  8.9832571520414888,  9.4963620702338645,   10.009466988426233,
  10.522571906618605,  11.035676824810977,  11.548781743003346,   12.061886661195718,
  12.57499157938809,   13.088096497580459,  13.601201415772834,   14.114306333965207,
  14.627411252157575,  15.140516170349947,  15.653621088542319,   16.166726006734692,
  16.67983092492706,   17.192935843119436,  17.706040761311804,   18.219145679504173,
  18.732250597696542,  19.245355515888917,  19.758460434081293,   20.271565352273662,
  20.784670270466037,  21.297775188658399,  21.810880106850774,   22.323985025043143,
  22.837089943235519,  23.350194861427894,  23.863299779620263,   24.376404697812632,
  24.889509616005,     25.402614534197376,  25.915719452389745,   26.42882437058212,
  26.941929288774496,  27.455034206966857,  27.968139125159233,   28.481244043351602,
  28.994348961543977,  29.507453879736346,  30.020558797928722,   30.533663716121083,
  31.046768634313459,  31.559873552505834,  32.072978470698203,   32.586083388890579,
  33.099188307082947,  33.612293225275316,  34.125398143467685,   34.63850306166006,
  35.151607979852436,  35.664712898044804,  36.177817816237173,   36.690922734429542,
  37.204027652621917,  37.717132570814286,  38.230237489006662,   38.743342407199037,
  39.256447325391399,  39.769552243583774,  40.282657161776143,   40.795762079968519,
  41.308866998160887,  41.821971916353263,  42.335076834545625,   42.848181752738,
  43.361286670930376,  43.874391589122745,  44.38749650731512,    44.900601425507489,
  45.413706343699857,  45.926811261892226,  46.439916180084602,   46.953021098276977,
  47.466126016469346,  47.979230934661722,  48.49233585285409,    49.005440771046459
};
static const double seed_l2[] = {
  -15.465736670825168, -14.952631760678704,  -14.439526855926783,  -13.926421960186271,
  -13.413317079499055, -12.900212223957897,  -12.387107410422457,  -11.874002667056242,
  -11.360898040905433, -10.847793610558963,  -10.334689507296465,  -9.821585950414315,
  -9.3084833062341268, -8.7953821866673412,  -8.2822836138439886,  -7.7691892950631622,
  -7.2561020819306483, -6.7430267368915375,  -6.2299712124645694,  -5.7169487847216214,
  -5.203981607611964,  -4.6911066236825878,  -4.1783853637324979,  -3.6659201121189766,
  -3.1538803476305142, -2.6425453803587842,  -2.1323714739810407,  -1.6240932836491104,
  -1.1188666558942233, -0.61844529314743968, -0.12534760919296908, 0.35708641659320772,
  0.82488392202068594, 1.2739397097988472,   1.7006996340154736,   2.1027340903104466,
  2.4789671675569345,  2.8295510388256648,   3.1555411873932298,   3.4585402192853665,
  3.7404060901222924,  4.003050917075905,    4.248319429504682,    4.4779250432304849,
  4.6934230781407615,  4.8962059226727472,   5.0875100864188401,   5.2684289479936357,
  5.4399275958735283,  5.6028577842429819,   5.7579719992662097,   5.9059361929556129,
  6.0473410533536489,  6.1827118435229034,   6.3125169205511078,   6.4371750768876348,
  6.5570618518063934,  6.6725149532955541,   6.7838389173505922,   6.8913091164112421,
  6.9951752135892011,  7.0956641453751876,   7.1929827030951259,   7.2873197725918128,
  7.3788482823653743,  7.4677269025647108,   7.5541015306100494,   7.6381065936706678,
  7.7198661935625124,  7.7994951157256036,   7.8770997206685776,   7.9527787335227496,
  8.0266239450430241,  8.0987208354541913,   8.1691491309075452,   8.237983300933541,
  8.3052930041092914,  8.3711434881701265,   8.4355959499535746,   8.49870785984767,
  8.5605332548038255,  8.6211230034511068,   8.6805250463996106,   8.7387846144346373,
  8.7959444269706122,  8.8520448728464256,   8.9071241752950794,   8.9612185427048452,
  9.0143623066015746,  9.0665880481183798,   9.1179267140764093,   9.1684077236755659,
  9.2180590666848445,  9.2669073939258944,   9.3149781007590384,   9.3622954042065576,
  9.4088824142823597,  9.4547612000390941,   9.4999528507922459,   9.5444775329351383,
  9.5883545427181485,  9.6316023553293135,   9.6742386705813104,   9.7162804554809554,
  9.7577439839317535,  9.7986448737968708,   9.8389981215293467,   9.8788181345576866,
  9.9181187615984516,  9.9569133210522498,   9.995214627626126,    10.033035017313082,
  10.070386370848329,  10.107280135752033,   10.143727347059029,   10.179738646828007,
  10.215324302514974,  10.250494224289204,   10.28525798136355,    10.319624817405529,
  10.353603665090271,  10.38720315985195,    10.420431652885835,   10.453297223449331,
  10.485807690506718,  10.517970623759052,   10.549793354097638,   10.581282983516761
};
static const double seed_excess[]
      = { 6.1753358278391097,    6.0043008618132454,    5.8332659002828269,
          5.6622309462619196,    5.491196004785424,     5.3201610842639759,
          5.1491261987472825,    4.978091371704922,     4.8070566423420082,
          4.6360220761492137,    4.4649877825259363,    4.2939539442183374,
          4.1229208664921373,    3.9518890592671454,    3.7808593743005607,
          3.6098332342918793,    3.4388130154404539,    3.2678026860633187,
          3.0968088721794071,    2.9258426341704524,    2.7549224252678455,
          2.5840790075557578,    2.4133635917085039,    2.2428612343815519,
          2.0727126695808824,    1.9031492872584768,    1.7345475882390291,
          1.5675098490203985,    1.4029734393286954,    1.2423353830459722,
          1.0875437143891078,    0.9410596767445758,    0.8055828744097806,
          0.68353225016186969,   0.57647514857281812,   0.48480026321689773,
          0.40778177764094869,   0.34392734582863604,   0.2913912861921395,
          0.24829847536608463,   0.21293506553740049,   0.18382949614404098,
          0.1597649878950238,    0.1397576313496558,    0.12302162413758055,
          0.10893307426790089,   0.096997435246730435,  0.086822210391566346,
          0.078094935522347919,  0.070565796951412851,  0.064034068440052438,
          0.058337587677805169,  0.053344605614107587,  0.048947468825911722,
          0.045057710753866553,  0.041602224096754847,  0.038520263494842277,
          0.035761087299319039,  0.033282092887395587,  0.031047334652797298,
          0.029026340027304309,  0.027193158708201048,  0.02552559525695508,
          0.024004586597296873,  0.022613694579378896,  0.021338690368349456,
          0.020167212465033169,  0.019088484051503096,  0.018093078356154146,
          0.017172723063508366,  0.016320136610995073,  0.015528890638604631,
          0.01479329397733431,   0.014108294447691572,  0.01346939544240322,
          0.012872584827660072,  0.012314274145954096,  0.011791246464117444,
          0.011300611501246616,  0.010839766907052573,  0.010406364752958419,
          0.0099982824548912053, 0.0096135974749496089, 0.0092505652546679418,
          0.0089075999195051825, 0.0085832573662971701, 0.0082762204050885746,
          0.0079852856766591263, 0.0077093521085613848, 0.0074474107074211648,
          0.0071985355144514873, 0.0069618755758773521, 0.0067366478007786501,
          0.0065221305964675569, 0.0063176581866246639, 0.0061226155300817542,
          0.0059364337690352986, 0.005758586144830824,  0.0055885843274874336,
          0.005425975111812642,  0.0052703374391074309, 0.0051212797083783901,
          0.0049784373454271336, 0.0048414706020774023, 0.0047100625610172475,
          0.0045839173246557952, 0.0044627583689254013, 0.0043463270451289393,
          0.0042343812148486482, 0.0041266940045974199, 0.0040230526684548185,
          0.0039232575480367959, 0.0038271211205584965, 0.0037344671264245566,
          0.0036451297690318629, 0.0035589529799031627, 0.0034757897432220464,
          0.0033955014743514145, 0.0033179574474397899, 0.0032430342677527424,
          0.0031706153848338747, 0.0031005906428307473, 0.0030328558649197479,
          0.0029673124687763508, 0.0029038671105825475, 0.0028424313551058678,
          0.0027829213697467825, 0.0027252576405383255 };

static inline double inverse_seed(
      const double target,
      const double *axis,
      const int descending,
      const double fallback) {
  const int count = sizeof(seed_eta) / sizeof(seed_eta[0]);
  /* Both callers form finite targets from logarithms of positive, finite moments. */
  if(descending ? target > axis[0] || target < axis[count - 1]
                : target < axis[0] || target > axis[count - 1]) {
    return fallback;
  }
  int lo = 0, hi = count - 1;
  while(hi - lo > 1) {
    const int mid = (lo + hi) / 2;
    if(descending ? target > axis[mid] : target < axis[mid]) {
      hi = mid;
    }
    else {
      lo = mid;
    }
  }
  return seed_eta[lo]
         + (seed_eta[hi] - seed_eta[lo]) * (target - axis[lo]) / (axis[hi] - axis[lo]);
}

static const double pi2 = 9.8696044010893586188;
static const double log2_value = 0.69314718055994530942;
static const double log3_value = 1.0986122886681096914;
static const double log6_value = 1.7917594692280550008;

/* For z in [0,1], approximate -Li_{k+1}(-z)/z. Coefficients are the
 * degree-23 Chebyshev interpolant, evaluated by Horner. No runtime table
 * initialization or quadrature; two 24-coefficient polynomials per call.
 * Reflection identities extend these polynomials to positive degeneracy.
 */
/* F2/(2! z), Chebyshev-interpolated polynomial; max error estimate 1.352e-22. */
static const double p2[24] = { -2.248332828569548e-08,
                               2.965159914232086e-07,
                               -1.8702810025600709e-06,
                               7.5443176971474346e-06,
                               -2.2003667815026364e-05,
                               4.9890618967023942e-05,
                               -9.271187047531363e-05,
                               0.00014771260438091065,
                               -0.00021048807653720967,
                               0.00027923700658860612,
                               -0.00035722477864214187,
                               0.00045265100772618074,
                               -0.00057798539811474499,
                               0.00075114879722706701,
                               -0.00099996938228129697,
                               0.0013717376840830888,
                               -0.0019531245090229213,
                               0.0029154518545549926,
                               -0.0046296296272460465,
                               0.0079999999999055046,
                               -0.015624999999997689,
                               0.037037037037037007,
                               -0.125,
                               1 };
/* F3/(3! z), Chebyshev-interpolated polynomial; max error estimate 7.179e-24. */
static const double p3[24] = { -1.2579308378785072e-09,
                               1.6674066097390702e-08,
                               -1.0586444397755028e-07,
                               4.3075323935496526e-07,
                               -1.2710569240463126e-06,
                               2.9280867328920245e-06,
                               -5.5609280261368138e-06,
                               9.1260889873344202e-06,
                               -1.3526404303874699e-05,
                               1.8868658189863346e-05,
                               -2.5655175667291752e-05,
                               3.4881133749346309e-05,
                               -4.8187588586939304e-05,
                               6.8292605702832375e-05,
                               -9.999838469002395e-05,
                               0.00015241555625674695,
                               -0.00024414059901957882,
                               0.00041649312571860386,
                               -0.00077160493814523387,
                               0.0015999999999949867,
                               -0.0039062499999998773,
                               0.012345679012345677,
                               -0.0625,
                               1 };

static double
negative_polynomials(double eta, double *q2, double *q3, double *dq2, double *dq3) {
  const double z = exp(-fabs(eta));
  double a = p2[0], b = p3[0], da = 0.0, db = 0.0;
  int i;
  for(i = 1; i < 24; ++i) {
    da = da * z + a;
    db = db * z + b;
    a = a * z + p2[i];
    b = b * z + p3[i];
  }
  *q2 = a;
  *q3 = b;
  *dq2 = da;
  *dq3 = db;
  return z;
}

/* Also return the logarithmic excess above the zero-temperature ratio,
 * log(F3/F2^(4/3)) - log(3^(4/3)/4). Use log1p in the degenerate tail
 * so the inversion does not subtract large, almost equal logarithms. */
static void log_integrals(
      double eta,
      double *l2,
      double *l3,
      double *excess,
      double *dl2,
      double *dexcess) {
  double a, b, da, db;
  const double minimum = (4.0 / 3.0) * log3_value - 2.0 * log2_value;
  const double z = negative_polynomials(eta, &a, &b, &da, &db);
  if(eta <= 0.0) {
    *dl2 = 1.0 + z * da / a;
    *dexcess = -1.0 / 3.0 + z * db / b - (4.0 / 3.0) * z * da / a;
    *l2 = log2_value + eta + log(a);
    *l3 = log6_value + eta + log(b);
    *excess = log6_value - (4.0 / 3.0) * log2_value - eta / 3.0 + log(b)
              - (4.0 / 3.0) * log(a) - minimum;
  }
  else if(eta < 1.0) {
    *l2 = log(2.0 * z * a + eta * (eta * eta + pi2) / 3.0);
    *l3
          = log(eta * eta * (eta * eta / 4.0 + pi2 / 2.0) + 7.0 * pi2 * pi2 / 60.0
                - 6.0 * z * b);
    *dl2 = (eta * eta + pi2 / 3.0 - 2.0 * z * (a + z * da)) * exp(-*l2);
    *dexcess = (eta * (eta * eta + pi2) + 6.0 * z * (b + z * db)) * exp(-*l3)
               - (4.0 / 3.0) * (*dl2);
    *excess = *l3 - (4.0 / 3.0) * (*l2) - minimum;
  }
  else {
    const double inverse = 1.0 / eta;
    const double u = inverse * inverse;
    const double c2 = log1p(pi2 * u + 6.0 * z * a * u * inverse);
    const double c3
          = log1p(2.0 * pi2 * u + (7.0 * pi2 * pi2 / 15.0 - 24.0 * z * b) * u * u);
    const double dc2
          = (-2.0 * pi2 * u * inverse
             + 6.0 * u * inverse * (-z * (a + z * da) - 3.0 * z * a * inverse))
            * exp(-c2);
    const double dc3
          = (-4.0 * pi2 * u * inverse
             + u * u
                     * (24.0 * z * (b + z * db)
                        - 4.0 * (7.0 * pi2 * pi2 / 15.0 - 24.0 * z * b) * inverse))
            * exp(-c3);
    *dl2 = 3.0 * inverse + dc2;
    *dexcess = dc3 - (4.0 / 3.0) * dc2;
    *l2 = 3.0 * log(eta) - log3_value + c2;
    *l3 = 4.0 * log(eta) - 2.0 * log2_value + c3;
    *excess = c3 - (4.0 / 3.0) * c2;
  }
}

static bool exp_energy_moment(double log_moment, double *moment) {
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024
  /* Largest binary64 argument below log(DBL_MAX). Its exponential is
   * more than 200 representable values below DBL_MAX. Checking the
   * argument also rejects overflow when exp rounds toward a finite value. */
  const double limit = 0x1.62e42fefa39efp+9;
#else
  const double limit = log(DBL_MAX);
#endif
  if(!(log_moment <= limit)) {
    return false;
  }
  const double value = exp(log_moment);
#if FLT_RADIX != 2 || DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024
  if(!isfinite(value)) {
    return false;
  }
#endif
  *moment = value;
  return true;
}

/* For calibration we need just the two moments, without derivatives or
 * logarithmic excess. Split the existing polynomials into four independent
 * chains to shorten the dependency path. */
static inline double moment_polynomial(const double *p, double z) {
  const double z2 = z * z, z4 = z2 * z2;
  double a = p[0], b = p[1], c = p[2], d = p[3];
  for(int k = 4; k < 24; k += 4) {
    a = a * z4 + p[k];
    b = b * z4 + p[k + 1];
    c = c * z4 + p[k + 2];
    d = d * z4 + p[k + 3];
  }
  return (a * z + b) * z2 + (c * z + d);
}

ghl_m1_neutrino_fermi_dirac_status_t
ghl_m1_neutrino_fermi_dirac_integrals(double eta, double *F2, double *F3) {
  double a, b, excess, derivative, dexcess;
  if(!F2 || !F3 || F2 == F3 || !isfinite(eta)) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  /* F2 and F3 reflection identities are well conditioned here. Keep
   * logarithmic evaluation in the dilute and extreme-degeneracy tails. */
  if(eta == 0.) {
    *F2 = 1.8030853547393914281;
    *F3 = 5.6821969769834755055;
    return ghl_m1_neutrino_fermi_dirac_success;
  }
  if(fabs(eta) <= 64.) {
    const double z = exp(-fabs(eta));
    const double f2 = 2. * z * moment_polynomial(p2, z);
    const double f3 = 6. * z * moment_polynomial(p3, z);
    *F2 = eta < 0. ? f2 : f2 + eta * (eta * eta + pi2) / 3.;
    *F3 = eta < 0. ? f3
                   : eta * eta * (eta * eta / 4. + pi2 / 2.) + 7. * pi2 * pi2 / 60. - f3;
    return ghl_m1_neutrino_fermi_dirac_success;
  }
  log_integrals(eta, &a, &b, &excess, &derivative, &dexcess);
  /* F3 bounds the range of F2. At nonpositive eta both moments are
   * small, and at large positive eta F3 grows faster (eta^4 vs eta^3). */
  double energy;
  if(!exp_energy_moment(b, &energy)) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  *F2 = exp(a);
  *F3 = energy;
  return ghl_m1_neutrino_fermi_dirac_success;
}

/* Keep the Newton step inside the bracket and periodically bisect so a
 * poor step cannot stall bracket contraction. */
static inline double bracketed_newton_step(
      double mid,
      double residual,
      double derivative,
      double lo,
      double hi,
      int iteration) {
  const double next = mid - residual / derivative;
  /* A strict open interval rejects nonfinite proposals as well. */
  if(!(next > lo && next < hi) || iteration % 8 == 7) {
    return lo + 0.5 * (hi - lo);
  }
  return next;
}

ghl_m1_neutrino_fermi_dirac_status_t ghl_m1_neutrino_fermi_dirac_invert(
      bool reconstruct,
      double ln,
      double target,
      double lo,
      double mid,
      double hi,
      double *eta,
      double *moment) {
  double l2, l3, excess, derivative, dexcess;
  const double scale = reconstruct ? target : fmax(1.0, fabs(target));
  /* Keep the moments synchronized with mid, including at the iteration limit. */
  log_integrals(mid, &l2, &l3, &excess, &derivative, &dexcess);
  for(int i = 0; i < 80; ++i) {
    /* Orient both functions so a negative residual raises the lower bound. */
    const double residual = reconstruct ? target - excess : l2 - target;
    if(fabs(residual) <= 4.0 * DBL_EPSILON * scale) {
      break;
    }
    if(residual < 0.0) {
      lo = mid;
    }
    else {
      hi = mid;
    }
    const double slope = reconstruct ? -dexcess : derivative;
    const double next = bracketed_newton_step(mid, residual, slope, lo, hi, i);
    if(next == mid) {
      break;
    }
    mid = next;
    log_integrals(mid, &l2, &l3, &excess, &derivative, &dexcess);
  }
  /* Reconstruction admits one rounding-sized step in eta near eta=0. */
  const double allowance
        = reconstruct ? 16.0 * DBL_EPSILON * fabs(dexcess) * fmax(1.0, fabs(mid)) : 0.0;
  const double value = reconstruct ? excess : l2;
  if(fabs(value - target) > 64.0 * DBL_EPSILON * scale + allowance) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  double result;
  if(reconstruct) {
    result = exp((ln - l2) / 3.0);
    if(!isfinite(result)) {
      return ghl_m1_neutrino_fermi_dirac_invalid_moments;
    }
  }
  else if(!exp_energy_moment(l3, &result)) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  *eta = mid;
  *moment = result;
  return ghl_m1_neutrino_fermi_dirac_success;
}

ghl_m1_neutrino_fermi_dirac_status_t
ghl_m1_neutrino_fermi_dirac_equilibrium(double n, double *eta, double *J) {
  double lo, hi, mid, target;
  if(!eta || !J || eta == J || !isfinite(n) || n < 0.0) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  if(n == 0.0) {
    *eta = -INFINITY;
    *J = 0.0;
    return ghl_m1_neutrino_fermi_dirac_success;
  }
  target = log(n);
  lo = target - log2_value;
  hi = fmax(1.0, exp((target + log3_value) / 3.0));
  mid = inverse_seed(target, seed_l2, 0, target < 1.0 ? lo : hi);
  return ghl_m1_neutrino_fermi_dirac_invert(false, target, target, lo, mid, hi, eta, J);
}

ghl_m1_neutrino_fermi_dirac_status_t ghl_m1_neutrino_fermi_dirac_reconstruct(
      double n,
      double J,
      double *temperature_ratio,
      double *eta) {
  double ln, lj, target, tolerance, lo, hi, mid;
  const double minimum = (4.0 / 3.0) * log3_value - 2.0 * log2_value;
  if(!temperature_ratio || !eta || temperature_ratio == eta || !isfinite(n)
     || !isfinite(J) || n < 0.0 || J < 0.0) {
    return ghl_m1_neutrino_fermi_dirac_invalid_moments;
  }
  if(n == 0.0) {
    if(J != 0.0) {
      return ghl_m1_neutrino_fermi_dirac_invalid_moments;
    }
    *temperature_ratio = 0.0;
    *eta = -INFINITY;
    return ghl_m1_neutrino_fermi_dirac_success;
  }
  if(J == 0.0) {
    return ghl_m1_neutrino_fermi_dirac_below_pauli_bound;
  }
  ln = log(n);
  lj = log(J);
  target = lj - (4.0 / 3.0) * ln - minimum;
  tolerance = 16.0 * DBL_EPSILON * (1.0 + fabs(lj) + (4.0 / 3.0) * fabs(ln));
  if(target < -tolerance) {
    return ghl_m1_neutrino_fermi_dirac_below_pauli_bound;
  }
  if(target <= tolerance) {
    *temperature_ratio = 0.0;
    *eta = INFINITY;
    return ghl_m1_neutrino_fermi_dirac_success;
  }
  /* Classical and Sommerfeld limits give generous finite brackets. */
  lo = fmin(
        -1.0, 3.0 * (log6_value - (4.0 / 3.0) * log2_value - minimum - target) - 2.0);
  hi = fmax(2.0, 2.0 * sqrt(2.0 * pi2 / (3.0 * target)));
  mid = inverse_seed(target, seed_excess, 1, target > 1.0 ? lo + 2.0 : 0.5 * hi);
  return ghl_m1_neutrino_fermi_dirac_invert(
        true, ln, target, lo, mid, hi, eta, temperature_ratio);
}
