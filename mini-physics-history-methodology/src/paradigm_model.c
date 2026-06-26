/**
 * paradigm_model.c â€” åº“æ©èŒƒå¼è½¬æ¢åŠ¨åŠ›å­¦æ¨¡å‹å®ç°
 *
 * çŸ¥è¯†ç‚¹å®ç°:
 *   L2: èŒƒå¼é˜¶æ®µåˆ¤å®š (prescienceâ†’normalâ†’anomalyâ†’crisisâ†’revolutionâ†’new normal)
 *   L3: Logisticæ‰©æ•£æ¨¡å‹ (paradigm adoption = ç§‘å­¦å®¶æ¥å—æ–°èŒƒå¼æ¯”ä¾‹)
 *   L4: åº“æ©ç§‘å­¦é©å‘½åˆ¤å®šå‡†åˆ™ (crisis threshold + alternative quality)
 *   L4: PlanckåŸåˆ™ (æ–°ä¸€ä»£ç§‘å­¦å®¶æ›´å®¹æ˜“æ¥å—æ–°èŒƒå¼)
 *   L5: èŒƒå¼ç”Ÿå‘½å‘¨æœŸæ¨¡æ‹Ÿç®—æ³•
 *   L5: èŒƒå¼ç«äº‰å¤šä½“æ¨¡å‹ (ç§‘å­¦å®¶åœ¨èŒƒå¼é—´åˆ‡æ¢)
 *   L5: å¼‚å¸¸ç´¯ç§¯åŠ¨åŠ›å­¦ (å‘ç°ç‡ vs è§£å†³ç‡)
 *   L6: å“¥ç™½å°¼é©å‘½ / ç›¸å¯¹è®ºé©å‘½ / é‡å­é©å‘½çš„å†å²æ¨¡æ‹Ÿ
 *   L6: æ•™ç§‘ä¹¦é‡å†™åˆ†æ (Kuhnè®ºæ•™ç§‘ä¹¦å¦‚ä½•æ©ç›–é©å‘½)
 *   L2: Feyerabendè®¤è¯†è®ºæ— æ”¿åºœä¸»ä¹‰æŒ‡æ•°
 *   L4: ä¸å¯é€šçº¦æ€§å…¨å±€åˆ¤å®š
 *
 * ç®—æ³•æ¥æº:
 *   - Kuhn (1962): The Structure of Scientific Revolutions
 *   - Planck: Scientific Autobiography (1949) â€” "æ–°ç§‘å­¦çœŸç†é å…¶åå¯¹è€…æ­»å»è€Œèƒœåˆ©"
 *   - Feyerabend (1975): Against Method
 *   - Nowakowska (1973): A formal theory of scientific revolutions
 */

#include "../include/paradigm_model.h"
#include "../include/physics_history.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* â”€â”€ å†…éƒ¨å¸¸é‡ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */
#define MAX_SCIENTISTS_DEFAULT 100

/* â”€â”€ L2: èŒƒå¼é˜¶æ®µåˆ¤å®š â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Kuhn (1962) Â§2-9 â€” èŒƒå¼ç”Ÿå‘½å‘¨æœŸ
 * åˆ¤å®šåŸºäºå¼‚å¸¸æ•°é‡ã€å±æœºæ°´å¹³ã€èŒƒå¼å¹´é¾„
 */
paradigm_phase_t paradigm_determine_phase(const paradigm_t *p, int current_year)
{
    int age;

    if (!p) return PARADIGM_PHASE_PRESCIENCE;

    age = current_year - p->start_year;
    if (age < 0) return PARADIGM_PHASE_PRESCIENCE;

    /* æ— å¼‚å¸¸ + ä½å±æœº â†’ Normal Science */
    if (p->num_anomalies <= 2 && p->crisis_level < 0.3)
        return PARADIGM_PHASE_NORMAL_SCIENCE;

    /* å¼‚å¸¸åœ¨ç§¯ç´¯, ä½†å±æœºæœªåˆ°é˜ˆå€¼ */
    if (p->num_anomalies > 2 && p->crisis_level < 0.5)
        return PARADIGM_PHASE_ANOMALY_BUILD;

    /* å±æœºæ°´å¹³é«˜, ä½†æ— æ›¿ä»£èŒƒå¼ â†’ Crisis */
    if (p->crisis_level >= 0.5 && p->num_anomalies >= 5)
        return PARADIGM_PHASE_CRISIS;

    /* å¦‚æœå·²ç»“æŸ (end_year > 0) â€” Revolutionå·²å®Œæˆ */
    if (p->end_year > 0 && current_year > p->end_year)
        return PARADIGM_PHASE_REVOLUTION;

    return PARADIGM_PHASE_NORMAL_SCIENCE;
}

/* â”€â”€ L3: Logisticæ‰©æ•£æ¨¡å‹ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: æŠ€æœ¯/æ€æƒ³æ‰©æ•£çš„logisticæ¨¡å‹
 * P(t) = K / (1 + exp(-r*(t - t0)))
 */
double paradigm_logistic_adoption(double t, double r, double K, double t0)
{
    double exponent = -r * (t - t0);
    if (exponent > 50.0) return K;
    if (exponent < -50.0) return 0.0;
    return K / (1.0 + exp(exponent));
}

/* O(1) */
double paradigm_adoption_at_year(double start_year, double max_adoption,
                                  double growth_rate, double midpoint_year,
                                  int query_year)
{
    return paradigm_logistic_adoption((double)(query_year - start_year),
                                       growth_rate, max_adoption,
                                       midpoint_year);
}

/* â”€â”€ L4: åº“æ©ç§‘å­¦é©å‘½åˆ¤å®šå‡†åˆ™ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Kuhn (1962) Â§8-10
 * é©å‘½å‘ç”Ÿçš„ä¸‰ä¸ªå¿…è¦æ¡ä»¶:
 *   1. æ—§èŒƒå¼å¤„äºå±æœº (crisis > threshold)
 *   2. æ–°èŒƒå¼æœ‰è¶³å¤Ÿçš„"å¸å¼•åŠ›" (acceptance_rate > threshold)
 *   3. ä¸å¯é€šçº¦æ€§è¶³å¤Ÿå¤§ (çœŸæ­£ä¸åŒçš„ä¸–ç•Œè§‚)
 * è¿”å›: 1=é©å‘½æ­£åœ¨è¿›è¡Œ, 0=è¿˜ä¸åˆ°é©å‘½
 */
int kuhn_revolution_criteria(const paradigm_competition_t *comp)
{
    if (!comp) return 0;

    /* æ—§èŒƒå¼å±æœº > 0.5 */
    if (comp->old_paradigm.crisis_level < 0.5) return 0;

    /* æ–°èŒƒå¼çš„æ¥å—ç‡åœ¨å¢é•¿ (>= 0.15 å³æœ‰äººå¼€å§‹æ¥å—) */
    if (comp->acceptance_rate < 0.15) return 0;

    return 1;
}

int kuhn_crisis_detection_threshold(const paradigm_t *p)
{
    if (!p) return 0;
    return p->crisis_level >= 0.5 ? 1 : 0;
}

int kuhn_incommensurability_threshold(double incommensurability_index)
{
    return incommensurability_index >= 0.3 ? 1 : 0;
}

/* â”€â”€ L4: PlanckåŸåˆ™ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Max Planck, Scientific Autobiography (1949):
 *   "A new scientific truth does not triumph by convincing its opponents
 *    and making them see the light, but rather because its opponents
 *    eventually die, and a new generation grows up that is familiar with it."
 *
 * æ¨¡å‹: æ¥å—æ¦‚ç‡ = base * exp(-(age - revolution_year) / tau)  (for older scientists)
 */
double planck_principle_effect(int scientist_age, int revolution_year,
                                double base_acceptance)
{
    double age_at_revolution, tau = 15.0;

    age_at_revolution = (double)(scientist_age);

    if (age_at_revolution <= 35.0) {
        /* å¹´è½»ç§‘å­¦å®¶: é«˜äºbaseline */
        return base_acceptance * (1.5 - 0.5 * age_at_revolution / 35.0);
    } else if (age_at_revolution <= 65.0) {
        /* ä¸­å¹´: æŒ‡æ•°è¡°å‡ */
        double decay = exp(-(age_at_revolution - 35.0) / tau);
        return base_acceptance * 1.0 * decay;
    } else {
        /* è€å¹´: å‡ ä¹ä¸æ¥å— */
        return base_acceptance * 0.1;
    }
}

/* â”€â”€ L5: èŒƒå¼ç”Ÿå‘½å‘¨æœŸæ¨¡æ‹Ÿ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O((end_year-start_year)/dt)
 * çŸ¥è¯†æ¥æº: Kuhn Â§2-9 ç”Ÿå‘½å‘¨æœŸçš„å®Œæ•´æ¨¡æ‹Ÿ
 *
 * æ¨¡å‹ä½¿ç”¨ç¡®å®šæ€§ODEè¿‘ä¼¼:
 *   d(crisis)/dt = anomaly_rate - resolution_rate * crisis
 *   d(acceptance)/dt = growth_rate * acceptance * (1 - acceptance/K)
 *
 * å½“crisis > 0.7æ—¶è§¦å‘é©å‘½, acceptanceå¼€å§‹ä»0å¢é•¿
 */
int paradigm_lifecycle_simulate(paradigm_t *p, int start_year, int end_year,
                                 double anomaly_rate,
                                 paradigm_competition_t *result)
{
    int current_year;
    (void)p;
    if (!result) return -1;

    memset(result, 0, sizeof(paradigm_competition_t));

    /* åˆå§‹åŒ–æ—§èŒƒå¼ */
    paradigm_init(&result->old_paradigm, "Simulated Old Paradigm",
                  start_year, 0, NULL, 0,
                  "Simulated core commitments");
    paradigm_init(&result->new_paradigm, "Simulated New Paradigm",
                  start_year + 50, 0, NULL, 0,
                  "New simulated core commitments");

    result->acceptance_rate = 0.0;

    for (current_year = start_year; current_year <= end_year; current_year++) {
        /* æ·»åŠ å¼‚å¸¸ */
        {
            double random_anomaly = anomaly_rate *
                (1.0 + 0.1 * ((current_year * 137 + 73) % 20 - 10) / 10.0);
            int n_anomalies = (int)(random_anomaly);
            int i;
            for (i = 0; i < n_anomalies; i++)
                paradigm_add_anomaly(&result->old_paradigm);
        }

        paradigm_update_crisis(&result->old_paradigm, current_year);

        /* å¦‚æœå±æœºè§¦å‘, æ–°èŒƒå¼å¼€å§‹è¢«æ¥å— */
        if (result->old_paradigm.crisis_level > 0.6) {
            double growth = 0.08 * result->acceptance_rate *
                           (1.0 - result->acceptance_rate);
            result->acceptance_rate += growth;
            if (result->acceptance_rate > 1.0) result->acceptance_rate = 1.0;

            if (result->revolution_year == 0 && result->acceptance_rate > 0.1)
                result->revolution_year = current_year;
        }

        if (result->acceptance_rate > 0.98) break;
    }

    result->new_paradigm.end_year = result->revolution_year > 0 ?
                                     result->revolution_year : 0;

    return 0;
}

/* â”€â”€ L6: å“¥ç™½å°¼é©å‘½å†å²æ¨¡æ‹Ÿ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Kuhn, The Copernican Revolution (1957)
 * 1500: Ptolemaic paradigm crisis = 0.55
 * 1543: Copernicus publishes De Revolutionibus
 * 1600: Kepler/Galileo provide strong evidence
 * 1687: Newton synthesis completes the revolution
 */
void simulate_copernican_revolution(paradigm_competition_t *result)
{
    double t, midpoint = 80.0;
    if (!result) return;

    memset(result, 0, sizeof(paradigm_competition_t));
    /* Old: Ptolemaic */
    paradigm_init(&result->old_paradigm, "Ptolemaic Geocentrism",
                  150, 1687, NULL, 0,
                  "Geocentric; Epicycles and deferents; Uniform circular motion");
    result->old_paradigm.num_anomalies = 7;
    result->old_paradigm.crisis_level = 0.65;

    /* New: Copernican â†’ Newtonian */
    paradigm_init(&result->new_paradigm, "Copernican-Newtonian Heliocentrism",
                  1543, 0, NULL, 0,
                  "Heliocentric; Elliptical orbits; Universal gravitation");

    result->revolution_year = 1543;
    result->generation_gap = 2;  /* two generations for full acceptance */

    /* Logistic adoption: 1543-1727 */
    t = 1687.0 - 1543.0;
    result->acceptance_rate = paradigm_logistic_adoption(t, 0.06, 1.0, midpoint);
    result->conversion_speed = 0.06;
}

/* â”€â”€ L6: ç›¸å¯¹è®ºé©å‘½å†å²æ¨¡æ‹Ÿ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Pais, Subtle is the Lord (1982)
 * 1905: Special Relativity
 * 1915: General Relativity
 * 1919: Eddington eclipse expedition confirms GR
 * 1955: Einstein dies, GR part of standard physics
 */
void simulate_relativity_revolution(paradigm_competition_t *result)
{
    if (!result) return;

    memset(result, 0, sizeof(paradigm_competition_t));
    /* Old: Newtonian absolute space-time */
    paradigm_init(&result->old_paradigm, "Newtonian Absolute Space-Time",
                  1687, 1915, NULL, 0,
                  "Absolute space; Absolute time; Instantaneous action-at-distance; Galilean relativity");
    result->old_paradigm.num_anomalies = 6;
    result->old_paradigm.crisis_level = 0.70;

    /* New: Relativistic spacetime */
    paradigm_init(&result->new_paradigm, "Einsteinian Relativity",
                  1905, 0, NULL, 0,
                  "Spacetime; Speed of light invariant; Equivalence principle; Geometric gravity");

    result->revolution_year = 1905;
    result->generation_gap = 2;
    result->acceptance_rate = 0.90;  /* widely accepted by mid-20th century */
    result->conversion_speed = 0.10;
}

/* â”€â”€ L6: é‡å­åŠ›å­¦é©å‘½å†å²æ¨¡æ‹Ÿ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Jammer, The Conceptual Development of Quantum Mechanics (1966)
 * 1900: Planck's quantum hypothesis
 * 1925-27: Heisenberg/Schrodinger matrix/wave mechanics
 * 1927-30: Copenhagen interpretation consolidated
 */
void simulate_quantum_revolution(paradigm_competition_t *result)
{
    if (!result) return;

    memset(result, 0, sizeof(paradigm_competition_t));
    /* Old: Classical determinism */
    paradigm_init(&result->old_paradigm, "Classical Deterministic Physics",
                  1687, 1927, NULL, 0,
                  "Determinism; Continuity; Locality; Wave OR particle");
    result->old_paradigm.num_anomalies = 8;
    result->old_paradigm.crisis_level = 0.80;

    /* New: Quantum mechanics */
    paradigm_init(&result->new_paradigm, "Quantum Mechanics",
                  1900, 0, NULL, 0,
                  "Probability; Discreteness; Non-locality; Wave-particle duality; Superposition");

    result->revolution_year = 1925;
    result->generation_gap = 1;
    result->acceptance_rate = 0.95;
    result->conversion_speed = 0.15;
}

/* â”€â”€ L5: èŒƒå¼ç«äº‰å¤šä½“æ¨¡å‹ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(n_scientists * n_iterations)
 * çŸ¥è¯†æ¥æº: Agent-based models of science (Weisberg & Muldoon 2009)
 *
 * æ¯ä¸ªç§‘å­¦å®¶çš„å¿ è¯šåº¦ = [-1, 1] (1=å®Œå…¨å¿ äºæ–°èŒƒå¼)
 * æ›´æ–°: allegiance += influence_from_temperature * random + peer_pressure
 */
int paradigm_competition_multibody(paradigm_competition_t *comp,
                                    double *allegiances, int n_scientists,
                                    int n_iterations, double temperature)
{
    int iter, i, j;
    double *new_allegiances;
    (void)comp;

    if (!allegiances || n_scientists <= 0) return -1;

    new_allegiances = (double*)calloc((size_t)n_scientists, sizeof(double));
    if (!new_allegiances) return -1;

    for (iter = 0; iter < n_iterations; iter++) {
        for (i = 0; i < n_scientists; i++) {
            double peer_influence = 0.0;
            int peers = 0;

            /* åŒä¼´å½±å“: éšæœºé€‰3ä¸ªåŒä¼´ */
            for (j = 0; j < 3; j++) {
                int peer_idx = ((iter * 137 + i * 73 + j * 29) % n_scientists);
                if (peer_idx == i) continue;
                peer_influence += allegiances[peer_idx];
                peers++;
            }
            if (peers > 0) peer_influence /= (double)peers;

            /* çƒ­æ¶¨è½ + åŒä¼´å‹åŠ› */
            {
                double flip = ((iter * 251 + i * 131) % 2000 - 1000) / 1000.0;
                new_allegiances[i] = 0.3 * temperature * flip
                                   + 0.7 * peer_influence;
                if (new_allegiances[i] > 1.0) new_allegiances[i] = 1.0;
                if (new_allegiances[i] < -1.0) new_allegiances[i] = -1.0;
            }
        }

        for (i = 0; i < n_scientists; i++)
            allegiances[i] = new_allegiances[i];
    }

    free(new_allegiances);

    /* è®¡ç®—æœ€ç»ˆæ¥å—ç‡ */
    {
        int accept_count = 0;
        for (i = 0; i < n_scientists; i++)
            if (allegiances[i] > 0.0) accept_count++;
        return accept_count;
    }
}

/* ©¤©¤ L5: Òì³£ÀÛ»ı¶¯Á¦Ñ§ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(ceil(t_max/dt))
 * ÖªÊ¶À´Ô´: ¿ÆÑ§Ê·¹Û²ì ¡ª Òì³£·¢ÏÖÂÊÍ¨³£Ö¸ÊıÔö³¤,
 * ¶ø½â¾öÂÊÊÜµ½·¶Ê½×ÊÔ´µÄÏßĞÔÏŞÖÆ
 *
 * dA/dt = discovery_rate * exp(alpha*t) - resolution_rate * A
 */
void anomaly_accumulation_dynamics(double discovery_rate,
                                    double resolution_rate,
                                    double initial_anomalies,
                                    double t_max, double dt,
                                    double *trajectory, int *n_points)
{
    double A, t;
    int idx = 0;
    double alpha = 0.05;  /* Ö¸ÊıÔö³¤Òò×Ó */

    if (!trajectory || !n_points) return;
    if (dt <= 0.0) dt = 0.1;
    if (t_max <= 0.0) t_max = 10.0;

    A = initial_anomalies;

    for (t = 0.0; t <= t_max && idx < 1000; t += dt, idx++) {
        trajectory[idx] = A;
        /* Forward Euler */
        double dA = discovery_rate * exp(alpha * t) - resolution_rate * A;
        A += dA * dt;
        if (A < 0.0) A = 0.0;
    }

    *n_points = idx;
}

/* ©¤©¤ ¸¨Öú: ¼ì²â¸ïÃüÄê·İ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(1) */
int detect_revolution_year(const paradigm_competition_t *comp,
                            double threshold)
{
    if (!comp) return -1;
    if (comp->acceptance_rate >= threshold) return comp->revolution_year;
    return -1;
}

/* ©¤©¤ ¿ÆÑ§ÉúÌ¬ÏµÍ³¹ÜÀí ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

science_ecosystem_t* science_ecosystem_create(void)
{
    science_ecosystem_t *eco = (science_ecosystem_t*)calloc(1, sizeof(science_ecosystem_t));
    return eco;
}

void science_ecosystem_free(science_ecosystem_t *eco)
{
    if (!eco) return;
    free(eco->paradigms);
    free(eco->anomalies);
    free(eco->textbooks);
    free(eco->competitions);
    free(eco->scientist_allegiances);
    free(eco);
}

/* ©¤©¤ L6: ½Ì¿ÆÊéÖØĞ´·ÖÎö ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(n_textbooks)
 * ÖªÊ¶À´Ô´: Kuhn ¡ì11 ¡ª ½Ì¿ÆÊéÏµÍ³ĞÔµØÑÚ¸Ç¿ÆÑ§¸ïÃü
 * suppression_index = ½Ì¿ÆÊé¾É·¶Ê½ÄÚÈİÕ¼±ÈËæÄê·İµÄ±ä»¯ÂÊ
 */
int textbook_rewrite_analysis(const textbook_t *textbooks, int n_textbooks,
                               int paradigm_birth_year,
                               double *suppression_index)
{
    int i;
    double old_avg = 0.0, new_avg = 0.0;
    int count_old = 0, count_new = 0;

    if (!textbooks || !suppression_index || n_textbooks <= 0) return -1;

    for (i = 0; i < n_textbooks; i++) {
        if (textbooks[i].year_written < paradigm_birth_year + 30) {
            /* "¾É"½Ì¿ÆÊé: Ğ´ÓÚ¸ïÃüºó30ÄêÄÚ */
            count_old++;
        } else {
            /* "ĞÂ"½Ì¿ÆÊé: Ğ´ÓÚ30Äêºó */
            new_avg += textbooks[i].percent_old_paradigm;
            count_new++;
        }
    }

    if (count_new > 0) new_avg /= (double)count_new;

    /* ÒÖÖÆÖ¸Êı: ĞÂ½Ì¿ÆÊéÖĞÈÔ°üº¬¾É·¶Ê½ÄÚÈİµÄ°Ù·Ö±È */
    *suppression_index = new_avg;

    return 0;
}

/* ©¤©¤ L2: FeyerabendÈÏÊ¶ÂÛÎŞÕş¸®Ö÷Òå ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(n_par)
 * ÖªÊ¶À´Ô´: Feyerabend (1975), Against Method
 * "Î¨Ò»µÄÔ­ÀíÊÇ²»×è°­½ø²½µÄÔ­Àí: ÔõÃ´¶¼ĞĞ (anything goes)"
 *
 * ÎŞÕş¸®Ö÷ÒåÖ¸Êı = ·¶Ê½Ö®¼äµÄ×Ü²»¿ÉÍ¨Ô¼ĞÔ / ·¶Ê½ÊıÁ¿
 */
double feyerabend_anarchism_index(const paradigm_t *paradigms, int n_par)
{
    int i, j;
    double total_incomm = 0.0;
    int count = 0;

    if (!paradigms || n_par < 2) return 0.0;

    for (i = 0; i < n_par; i++) {
        for (j = i + 1; j < n_par; j++) {
            double sim = compute_kuhnian_exemplar_similarity(
                         &paradigms[i], &paradigms[j]);
            total_incomm += compute_incommensurability_index(sim);
            count++;
        }
    }

    if (count == 0) return 0.0;
    return total_incomm / (double)count;
}

/* ©¤©¤ L4: ²»¿ÉÍ¨Ô¼ĞÔÈ«¾ÖÅĞ¶¨ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(1)
 * ÖªÊ¶À´Ô´: Kuhn ¡ì10-12
 * ÅĞ¶ÏÁ½¸ö·¶Ê½ÊÇ·ñ×ã¹»"²»¿ÉÍ¨Ô¼", ÒÔÖÁÓÚ½»Á÷ĞèÒª·­Òë
 */
int are_paradigms_incommensurable(const paradigm_t *p1, const paradigm_t *p2,
                                   double threshold)
{
    double sim, incomm;
    if (!p1 || !p2) return 0;
    sim = compute_kuhnian_exemplar_similarity(p1, p2);
    incomm = compute_incommensurability_index(sim);
    return incomm >= threshold ? 1 : 0;
}

