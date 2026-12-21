// The bundled waveguide scenes, run exactly as they ship, must give the results
// that docs/SCENES.md promises.

#include "sweep_csv.h"
#include "config_loader.h"

#include <check.h>

static int run_scene(const char* path, Row* rows) {
    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
    if (!config_loader_parse_file(path, &cfg, NULL, 0)) return 0;
    cfg.run_mode = SIM_RUN_MODE_SWEEP;
    int n = run_sweep(&cfg, rows);
    return (n == cfg.sweep_points) ? n : 0;
}

START_TEST(test_waveguide_scene_matches_theory) {
    static Row rows[SWEEP_MAX_POINTS];
    int n = run_scene(CONFIGS_DIR "/waveguide.json", rows);
    ck_assert_msg(n > 0, "waveguide.json gives no sweep");

    /* WR-90 guide, 200 cells wide, with a 110 cell block of epsr = 2.4 */
    const double width = 22.86e-3;
    double worst = report("waveguide.json: worst |S11| or |S21| error",
                          worst_section_error(rows, n, 2.4, width, 110.0 * width / 200.0));
    ck_assert_msg(worst < 0.02, "S-parameters are off by %.4f", worst);
}
END_TEST

static const Row* row_at(const Row* rows, int n, double freq) {
    for (int k = 0; k < n; k++) {
        if (fabs(rows[k].freq - freq) < 1e6) return &rows[k];
    }
    return NULL;
}

/* Published: M.H. Bakr, J.W. Bandler, N. Georgieva, K. Madsen, "A hybrid
 * aggressive space mapping algorithm for EM optimization", report SOS-98-34-R,
 * McMaster University, 1998, six-section H-plane filter. Passband from eq. (13),
 * |S11| read from the HFSS markers in Fig. 11 to about 0.005. */
START_TEST(test_iris_filter_scene_matches_published_response) {
    static const double published[][2] = {
        { 5.4, 0.131 }, { 5.6, 0.114 }, { 5.8, 0.048 }, { 6.0, 0.119 }, { 6.2, 0.056 },
        { 6.4, 0.055 }, { 6.6, 0.128 }, { 6.8, 0.125 }, { 7.0, 0.058 }, { 7.2, 0.031 },
        { 7.4, 0.099 }, { 7.6, 0.118 }, { 7.8, 0.085 }, { 8.0, 0.012 }, { 8.2, 0.070 },
        { 8.4, 0.119 }, { 8.6, 0.111 }, { 8.8, 0.031 }, { 9.0, 0.119 }
    };
    const double ripple = 0.16, low_edge = 5.4, high_edge = 9.0;

    static Row rows[SWEEP_MAX_POINTS];
    int n = run_scene(CONFIGS_DIR "/iris_filter.json", rows);
    ck_assert_msg(n > 0, "iris_filter.json gives no sweep");

    /* Passband: from the centre outwards until |S11| rises above the ripple */
    int centre = 0;
    while (centre < n - 1 && rows[centre].freq < 7.2e9) centre++;
    int a = centre, b = centre;
    while (a > 0 && rows[a].s11 <= ripple) a--;
    while (b < n - 1 && rows[b].s11 <= ripple) b++;
    ck_assert_msg(a < centre && b > centre && rows[a].s11 > ripple && rows[b].s11 > ripple,
                  "No passband around 7.2 GHz");
    double low = rows[a].freq + (rows[a + 1].freq - rows[a].freq) *
                 (rows[a].s11 - ripple) / (rows[a].s11 - rows[a + 1].s11);
    double high = rows[b].freq - (rows[b].freq - rows[b - 1].freq) *
                  (rows[b].s11 - ripple) / (rows[b].s11 - rows[b - 1].s11);
    low *= 1e-9;
    high *= 1e-9;

    double worst = 0.0, sum = 0.0;
    int count = (int)(sizeof(published) / sizeof(published[0]));
    for (int k = 0; k < count; k++) {
        const Row* row = row_at(rows, n, published[k][0] * 1e9);
        ck_assert_msg(row != NULL, "%.1f GHz is not in the sweep", published[k][0]);
        double diff = fabs(row->s11 - published[k][1]);
        worst = fmax(worst, diff);
        sum += diff * diff;
    }

    printf("  iris_filter.json: passband %.3f-%.3f GHz (published %.1f-%.1f), "
           "centre %.3f GHz (published %.1f)\n", low, high, low_edge, high_edge,
           0.5 * (low + high), 0.5 * (low_edge + high_edge));
    report("iris_filter.json: worst |S11| difference", worst);
    report("iris_filter.json: rms |S11| difference", sqrt(sum / count));
    report("iris_filter.json: worst power error", worst_power_error(rows, n));

    ck_assert_double_eq_tol(low, low_edge, 0.05);
    ck_assert_double_eq_tol(high, high_edge, 0.05);
    ck_assert_double_eq_tol(0.5 * (low + high), 0.5 * (low_edge + high_edge), 0.05);
    ck_assert_msg(worst < 0.1, "|S11| differs from the published curve by %.3f", worst);
    ck_assert_msg(worst_power_error(rows, n) < 0.02, "Power is not conserved");
}
END_TEST

int main(void) {
    Suite* s = suite_create("scenes");
    TCase* tc = tcase_create("bundled");
    tcase_add_test(tc, test_waveguide_scene_matches_theory);
    tcase_add_test(tc, test_iris_filter_scene_matches_published_response);
    suite_add_tcase(s, tc);
    SRunner* sr = srunner_create(s);
    srunner_run_all(sr, CK_ENV);
    int failed = srunner_ntests_failed(sr);
    srunner_free(sr);
    return failed ? 1 : 0;
}
