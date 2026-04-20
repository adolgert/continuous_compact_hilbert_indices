/*
 * test_neighbor.c
 *
 * Tests for the neighbor index computation in hilbert_affine.c.
 * For each test box, exhaustively decodes every Hilbert index, then
 * checks every coordinate neighbor against a reference full encode.
 */

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

typedef __uint128_t hindex_t;
typedef uint32_t coord_t;

/* From hilbert_affine.c */
extern hindex_t hilbert_affine_encode(const coord_t *point, const int *m, int n);
extern void hilbert_affine_decode(hindex_t h, const int *m, int n, coord_t *point);

#define MAX_DIMS 32
#define MAX_LEVELS 32

/* Forward-declare the neighbor types and functions from hilbert_affine.c.
 * These are defined in hilbert_affine.c but not in a header, so we
 * replicate the struct layout here for the test. */
typedef struct
{
  uint32_t e;
  uint32_t d;
} hilbert_state_t;

typedef struct
{
  int mmax;
  int total_bits;
  int k_level[MAX_LEVELS + 1];
  int axes_ordered[MAX_DIMS];
} hilbert_curve_t;

typedef struct
{
  int n;
  int mmax;
  int m[MAX_DIMS];
  int total_bits;
  hilbert_curve_t curve;
  int axis_pos[MAX_LEVELS + 1][MAX_DIMS];
  hilbert_state_t st_entry[MAX_LEVELS + 1];
  uint32_t w[MAX_LEVELS + 1];
  coord_t point[MAX_DIMS];
  hindex_t h;
} hilbert_neighbor_cache_t;

extern void hilbert_neighbor_init(hilbert_neighbor_cache_t *cache, hindex_t h,
                                  const int *m, int n);
extern hindex_t hilbert_neighbor_index(const hilbert_neighbor_cache_t *cache,
                                       int axis, int delta);

static int test_box(const char *label, const int *m, int n, bool verbose)
{
  int total_bits = 0;
  for (int i = 0; i < n; i++)
    total_bits += m[i];

  uint64_t max_h = (1ULL << total_bits) - 1;

  printf("  %s (", label);
  for (int i = 0; i < n; i++)
  {
    if (i > 0) printf("x");
    printf("%d", 1 << m[i]);
  }
  printf(", %d bits): ", total_bits);
  fflush(stdout);

  hilbert_neighbor_cache_t cache;
  int errors = 0;
  int total_tests = 0;

  for (uint64_t h = 0; h <= max_h; h++)
  {
    hilbert_neighbor_init(&cache, (hindex_t)h, m, n);

    /* Verify the cached decode matches a fresh decode. */
    coord_t ref_point[MAX_DIMS];
    hilbert_affine_decode((hindex_t)h, m, n, ref_point);
    for (int i = 0; i < n; i++)
    {
      if (cache.point[i] != ref_point[i])
      {
        if (errors < 5)
          printf("\n    DECODE MISMATCH h=%llu axis=%d: cache=%u ref=%u",
                 (unsigned long long)h, i, cache.point[i], ref_point[i]);
        errors++;
      }
    }

    /* Test each neighbor. */
    for (int axis = 0; axis < n; axis++)
    {
      for (int delta = -1; delta <= 1; delta += 2)
      {
        total_tests++;

        hindex_t h_neighbor = hilbert_neighbor_index(&cache, axis, delta);

        /* Compute reference. */
        coord_t neighbor_point[MAX_DIMS];
        memcpy(neighbor_point, ref_point, (size_t)n * sizeof(coord_t));

        bool valid = true;
        if (delta > 0)
        {
          if (neighbor_point[axis] >= (1U << m[axis]) - 1)
            valid = false;
          else
            neighbor_point[axis]++;
        }
        else
        {
          if (neighbor_point[axis] == 0)
            valid = false;
          else
            neighbor_point[axis]--;
        }

        hindex_t h_ref = valid ? hilbert_affine_encode(neighbor_point, m, n) : (hindex_t)-1;

        if (h_neighbor != h_ref)
        {
          if (errors < 10 && verbose)
          {
            printf("\n    ERROR h=%llu axis=%d delta=%+d: got=%llu expected=%llu",
                   (unsigned long long)h, axis, delta,
                   (unsigned long long)h_neighbor,
                   (unsigned long long)h_ref);
          }
          errors++;
        }
      }
    }
  }

  if (errors == 0)
    printf("%d tests PASSED\n", total_tests);
  else
    printf("%d ERRORS in %d tests\n", errors, total_tests);

  return errors;
}

int main(int argc, char **argv)
{
  bool verbose = false;
  for (int i = 1; i < argc; i++)
  {
    if (strcmp(argv[i], "-v") == 0 || strcmp(argv[i], "--verbose") == 0)
      verbose = true;
  }

  printf("Neighbor Index Tests\n");
  printf("====================\n\n");

  int total_errors = 0;

  /* Isotropic boxes. */
  printf("Isotropic boxes:\n");
  {
    int m1[] = {1};
    total_errors += test_box("1D [1]", m1, 1, verbose);
  }
  {
    int m2[] = {2, 2};
    total_errors += test_box("2D [2,2]", m2, 2, verbose);
  }
  {
    int m3[] = {3, 3, 3};
    total_errors += test_box("3D [3,3,3]", m3, 3, verbose);
  }
  {
    int m4[] = {2, 2, 2, 2};
    total_errors += test_box("4D [2,2,2,2]", m4, 4, verbose);
  }

  /* Anisotropic boxes (2 distinct extents). */
  printf("\nAnisotropic boxes (2 distinct extents):\n");
  {
    int m[] = {2, 1};
    total_errors += test_box("2D [2,1]", m, 2, verbose);
  }
  {
    int m[] = {3, 2};
    total_errors += test_box("2D [3,2]", m, 2, verbose);
  }
  {
    int m[] = {3, 3, 2};
    total_errors += test_box("3D [3,3,2]", m, 3, verbose);
  }
  {
    int m[] = {3, 2, 2};
    total_errors += test_box("3D [3,2,2]", m, 3, verbose);
  }

  /* Anisotropic boxes (3+ distinct extents). */
  printf("\nAnisotropic boxes (3+ distinct extents):\n");
  {
    int m[] = {3, 2, 1};
    total_errors += test_box("3D [3,2,1]", m, 3, verbose);
  }
  {
    int m[] = {4, 3, 2, 1};
    total_errors += test_box("4D [4,3,2,1]", m, 4, verbose);
  }
  {
    int m[] = {3, 2, 2, 1};
    total_errors += test_box("4D [3,2,2,1]", m, 4, verbose);
  }

  /* Edge case: one axis with extent 1 (m_j = 0). */
  printf("\nEdge cases:\n");
  {
    int m[] = {3, 0};
    total_errors += test_box("2D [3,0]", m, 2, verbose);
  }
  {
    int m[] = {2, 2, 0};
    total_errors += test_box("3D [2,2,0]", m, 3, verbose);
  }

  printf("\n====================\n");
  if (total_errors == 0)
    printf("All neighbor tests PASSED\n");
  else
    printf("FAILED: %d total errors\n", total_errors);

  return total_errors > 0 ? 1 : 0;
}
