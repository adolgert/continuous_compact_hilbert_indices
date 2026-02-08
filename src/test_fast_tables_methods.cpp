// Integration test for generate_fast_tables methods and values.
// Verifies method attributes and exact child_entry/child_dir values
// for closed-form BRGC and hub-state paths.

#include "closed_form_brgc.h"

extern "C" {
#include "tables_hdf5.h"
}

#include <cstdint>
#include <cstring>
#include <exception>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

using hilbertgen::Tables;
using hilbertgen::build_tables_hub_state;
using hilbertgen::generate_brgc_closed_forms;
using hilbertgen::is_brgc;
using hilbertgen::METHOD_ALL_ONES;
using hilbertgen::METHOD_ALT_A;
using hilbertgen::METHOD_ALT_B;
using hilbertgen::METHOD_HAMILTON;
using hilbertgen::METHOD_RANDOM;

static bool compare_tables_ctx(hilbert_tables_ctx_t *ctx, int k,
                               const std::vector<uint32_t> &exp_entry,
                               const std::vector<uint32_t> &exp_dir,
                               std::string *err)
{
    const uint32_t n = 1u << k;
    if (exp_entry.size() != n || exp_dir.size() != n)
    {
        if (err)
            *err = "expected table size mismatch";
        return false;
    }

    for (uint32_t w = 0; w < n; w++)
    {
        uint16_t got_entry = hilbert_child_entry_ctx(ctx, k, w);
        uint16_t got_dir = hilbert_child_dir_ctx(ctx, k, w);
        uint16_t want_entry = static_cast<uint16_t>(exp_entry[w]);
        uint16_t want_dir = static_cast<uint16_t>(exp_dir[w]);

        if (got_entry != want_entry)
        {
            if (err)
            {
                *err = "child_entry mismatch at w=" + std::to_string(w) +
                       " got=" + std::to_string(got_entry) +
                       " want=" + std::to_string(want_entry);
            }
            return false;
        }
        if (got_dir != want_dir)
        {
            if (err)
            {
                *err = "child_dir mismatch at w=" + std::to_string(w) +
                       " got=" + std::to_string(got_dir) +
                       " want=" + std::to_string(want_dir);
            }
            return false;
        }
    }

    return true;
}

static void usage(const char *prog)
{
    std::cerr << "Usage: " << prog << " FILE.h5 [--verbose]\n";
}

int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        usage(argv[0]);
        return 1;
    }

    const char *filename = argv[1];
    bool verbose = false;
    for (int i = 2; i < argc; i++)
    {
        if (std::string(argv[i]) == "--verbose" || std::string(argv[i]) == "-v")
            verbose = true;
    }

    hilbert_tables_ctx_t *ctx = hilbert_tables_open(filename);
    if (!ctx)
    {
        std::cerr << "Failed to open " << filename << "\n";
        return 1;
    }

    const char *families[] = {"brgc", "theoremd", "balanced", "corollaryb", "random"};
    const int max_k = 10;

    std::set<std::string> allowed_methods = {
        METHOD_HAMILTON,
        METHOD_ALT_A,
        METHOD_ALT_B,
        METHOD_ALL_ONES,
        METHOD_RANDOM,
    };

    int failures = 0;

    for (int k = 1; k <= max_k; k++)
    {
        if (verbose)
            std::cout << "k=" << k << "\n";

        for (const char *family : families)
        {
            int gray_count = hilbert_tables_gray_count(ctx, family, k);
            if (gray_count <= 0)
                continue;

            for (int gi = 0; gi < gray_count; gi++)
            {
                const uint32_t n = 1u << k;
                std::vector<uint16_t> gray16(n);
                if (hilbert_tables_read_gray(ctx, family, k, gi, gray16.data()) < 0)
                {
                    std::cerr << "FAIL: unable to read gray for " << family
                              << "/k=" << k << "/gi=" << gi << "\n";
                    failures++;
                    continue;
                }

                std::vector<uint32_t> gray32(n);
                for (uint32_t w = 0; w < n; w++)
                    gray32[w] = gray16[w];

                const bool is_brgc_curve = (std::strcmp(family, "brgc") == 0) && is_brgc(k, gray32);

                std::map<std::string, Tables> closed_form_map;
                if (is_brgc_curve)
                {
                    auto closed_forms = generate_brgc_closed_forms(k);
                    for (const auto &pair : closed_forms)
                    {
                        closed_form_map[pair.second] = pair.first;
                    }
                }

                int path_count = hilbert_tables_path_count(ctx, family, k, gi);
                if (path_count <= 0)
                {
                    std::cerr << "FAIL: no paths for " << family
                              << "/k=" << k << "/gi=" << gi << "\n";
                    failures++;
                    continue;
                }

                std::set<std::string> found_methods;
                std::set<std::string> found_closed_methods;
                bool hub_checked = false;
                Tables hub_tables;

                for (int pi = 0; pi < path_count; pi++)
                {
                    if (hilbert_tables_select(ctx, family, gi, pi) < 0)
                    {
                        std::cerr << "FAIL: select failed for " << family
                                  << "/k=" << k << "/gi=" << gi << "/pi=" << pi << "\n";
                        failures++;
                        continue;
                    }

                    if (hilbert_tables_preload(ctx, k) < 0)
                    {
                        std::cerr << "FAIL: preload failed for " << family
                                  << "/k=" << k << "/gi=" << gi << "/pi=" << pi << "\n";
                        failures++;
                        continue;
                    }

                    char method_buf[32] = {0};
                    if (hilbert_tables_get_method(ctx, family, k, gi, pi,
                                                  method_buf, sizeof(method_buf)) < 0)
                    {
                        std::cerr << "FAIL: missing method attribute for " << family
                                  << "/k=" << k << "/gi=" << gi << "/pi=" << pi << "\n";
                        failures++;
                        continue;
                    }

                    std::string method(method_buf);
                    found_methods.insert(method);

                    if (allowed_methods.count(method) == 0)
                    {
                        std::cerr << "FAIL: unknown method '" << method << "' for "
                                  << family << "/k=" << k << "/gi=" << gi
                                  << "/pi=" << pi << "\n";
                        failures++;
                        continue;
                    }

                    auto closed_it = closed_form_map.find(method);
                    if (closed_it != closed_form_map.end())
                    {
                        if (!is_brgc_curve)
                        {
                            std::cerr << "FAIL: closed-form method '" << method
                                      << "' used for non-BRGC " << family
                                      << "/k=" << k << "/gi=" << gi << "\n";
                            failures++;
                            continue;
                        }

                        std::string err;
                        if (!compare_tables_ctx(ctx, k,
                                                closed_it->second.child_entry,
                                                closed_it->second.child_dir,
                                                &err))
                        {
                            std::cerr << "FAIL: closed-form mismatch (" << method
                                      << ") for " << family << "/k=" << k
                                      << "/gi=" << gi << "/pi=" << pi
                                      << ": " << err << "\n";
                            failures++;
                        }
                        else
                        {
                            found_closed_methods.insert(method);
                        }
                        continue;
                    }

                    if (method == METHOD_ALL_ONES)
                    {
                        if (!hub_checked)
                        {
                            try
                            {
                                hub_tables = build_tables_hub_state(k, gray32);
                            }
                            catch (const std::exception &e)
                            {
                                std::cerr << "FAIL: hub-state build failed for "
                                          << family << "/k=" << k << "/gi=" << gi
                                          << ": " << e.what() << "\n";
                                failures++;
                                continue;
                            }
                            hub_checked = true;
                        }

                        std::string err;
                        if (!compare_tables_ctx(ctx, k,
                                                hub_tables.child_entry,
                                                hub_tables.child_dir,
                                                &err))
                        {
                            std::cerr << "FAIL: hub-state mismatch for " << family
                                      << "/k=" << k << "/gi=" << gi << "/pi=" << pi
                                      << ": " << err << "\n";
                            failures++;
                        }
                        continue;
                    }

                    if (method == METHOD_RANDOM)
                    {
                        // Random paths should not match closed-form or hub-state tables.
                        bool matches_closed = false;
                        if (is_brgc_curve)
                        {
                            for (const auto &kv : closed_form_map)
                            {
                                std::string err;
                                if (compare_tables_ctx(ctx, k,
                                                       kv.second.child_entry,
                                                       kv.second.child_dir,
                                                       &err))
                                {
                                    matches_closed = true;
                                    break;
                                }
                            }
                        }

                        if (!hub_checked)
                        {
                            try
                            {
                                hub_tables = build_tables_hub_state(k, gray32);
                            }
                            catch (const std::exception &e)
                            {
                                std::cerr << "FAIL: hub-state build failed for random path "
                                          << family << "/k=" << k << "/gi=" << gi
                                          << ": " << e.what() << "\n";
                                failures++;
                                continue;
                            }
                            hub_checked = true;
                        }

                        bool matches_hub = false;
                        {
                            std::string err;
                            if (compare_tables_ctx(ctx, k,
                                                   hub_tables.child_entry,
                                                   hub_tables.child_dir,
                                                   &err))
                            {
                                matches_hub = true;
                            }
                        }

                        if (matches_closed || matches_hub)
                        {
                            std::cerr << "FAIL: random path matches "
                                      << (matches_hub ? "hub-state" : "closed-form")
                                      << " for " << family << "/k=" << k
                                      << "/gi=" << gi << "/pi=" << pi << "\n";
                            failures++;
                        }
                        continue;
                    }

                }

                if (is_brgc_curve)
                {
                    for (const auto &kv : closed_form_map)
                    {
                        if (found_methods.count(kv.first) == 0)
                        {
                            std::cerr << "FAIL: missing closed-form method '" << kv.first
                                      << "' for brgc/k=" << k << "/gi=" << gi << "\n";
                            failures++;
                        }
                    }
                }
                else
                {
                    for (const std::string &m : found_methods)
                    {
                        if (m == METHOD_HAMILTON || m == METHOD_ALT_A || m == METHOD_ALT_B)
                        {
                            std::cerr << "FAIL: non-BRGC family has closed-form method '" << m
                                      << "' for " << family << "/k=" << k << "/gi=" << gi << "\n";
                            failures++;
                        }
                    }
                }
            }
        }
    }

    hilbert_tables_close(ctx);

    if (failures == 0)
    {
        std::cout << "All fast-table method/value checks passed.\n";
        return 0;
    }

    std::cerr << "Integration failures: " << failures << "\n";
    return 1;
}
