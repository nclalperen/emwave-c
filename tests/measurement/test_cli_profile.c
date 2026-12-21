// The time printed by --profile must be the time that really passed, whatever
// the number of threads.

#include "app_bootstrap.h"
#include "cli_runner.h"

#include <check.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#ifdef _OPENMP
#include <omp.h>
#endif

static double now_seconds(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void check_reported_time(int threads) {
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    SimulationConfig cfg = SIM_CONFIG_DEFAULTS;
    cfg.run_mode = SIM_RUN_MODE_FIXED_STEPS;
    cfg.run_steps = 600;
    cfg.enable_profile = 1;

    SimulationBootstrap bootstrap;
    ck_assert_int_eq(simulation_bootstrap_with_config(&cfg, &bootstrap), 1);

    const char* path = TEST_TMP_DIR "/profile_stderr.txt";
    ck_assert_msg(freopen(path, "w", stderr) != NULL, "Cannot open %s", path);
    double start = now_seconds();
    int ok = cli_runner_execute(&bootstrap.config, bootstrap.sim);
    double real = now_seconds() - start;
    fflush(stderr);
    simulation_bootstrap_shutdown(&bootstrap);
    ck_assert_int_eq(ok, 1);

    double reported = -1.0;
    char line[256];
    FILE* log = fopen(path, "r");
    ck_assert_msg(log != NULL, "Cannot open %s", path);
    while (fgets(line, sizeof(line), log)) {
        sscanf(line, "Profile: %*d steps in %lf s", &reported);
    }
    fclose(log);

    printf("%d thread(s): real %.3f s, reported %.3f s\n", threads, real, reported);
    ck_assert_msg(fabs(reported - real) <= 0.02 + 0.05 * real,
                  "%d thread(s): reported %.3f s but %.3f s passed",
                  threads, reported, real);
}

START_TEST(test_profile_matches_real_time_1_thread) {
    check_reported_time(1);
}
END_TEST

START_TEST(test_profile_matches_real_time_4_threads) {
    check_reported_time(4);
}
END_TEST

int main(void) {
    Suite* s = suite_create("cli_profile");
    TCase* tc = tcase_create("profile");
    tcase_add_test(tc, test_profile_matches_real_time_1_thread);
    tcase_add_test(tc, test_profile_matches_real_time_4_threads);
    suite_add_tcase(s, tc);
    SRunner* sr = srunner_create(s);
    srunner_run_all(sr, CK_ENV);
    int failed = srunner_ntests_failed(sr);
    srunner_free(sr);
    return failed ? 1 : 0;
}
