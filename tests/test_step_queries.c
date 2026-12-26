/* cc -std=c11 -Iinclude src/phys.c tests/test_step_queries.c -lm -o test_step_queries */
#include "phys.h"
#include <stdio.h>
#include <math.h>
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "line %d: %s\n", __LINE__, #c); bad++; } } while (0)
int main(void) {
    int bad = 0, out[2];
    for (int n = 1; n <= 8; n *= 2) {
        PhysWorld *w = phys_world_create();
        int i = phys_body_create(w);
        phys_set_substeps(w, n);
        phys_set_gravity(w, 0, 0, 0);
        phys_body_set_drag(w, i, 0, 0);
        phys_body_set_sleep(w, i, n == 1);
        phys_add_force(w, i, 8, 0, 0);
        phys_add_torque(w, i, 0, 0, 1);
        phys_world_step(w, .125f);
        float x, y, z;
        phys_body_get_vel(w, i, &x, &y, &z);
        CHECK(fabsf(x - 1) < 1e-5f);
        phys_body_get_omega(w, i, &x, &y, &z);
        CHECK(fabsf(z - 1.25f) < 1e-5f);
        phys_world_step(w, .125f);
        phys_body_get_vel(w, i, &x, &y, &z);
        CHECK(fabsf(x - 1) < 1e-5f); /* force is consumed only once */
        phys_world_destroy(w);
    }
    PhysWorld *w = phys_world_create();
    int i = phys_body_create(w);
    phys_body_set_layer(w, i, 3, 1u << 1);
    phys_body_set_pos(w, i, 5, 6, 7);
    phys_col_box(w, i, 1, 2, 1);
    CHECK(phys_raycast(w, 1, 6, 7, 1, 0, 0, 10, 1u<<3).hit);
    CHECK(!phys_raycast(w, 1, 6, 7, 1, 0, 0, 10, 1u<<1).hit);
    CHECK(phys_overlap_box(w, 5,6,7, 1,1,1, 1u<<3, out, 2) == 1);
    CHECK(phys_overlap_sphere(w, 5,6,7, 1, 1u<<3, out, 2) == 1);
    CHECK(phys_sphere_cast(w, 1,6,7, 1,0,0, .5f,10, 1u<<3).hit);
    phys_body_set_pos(w, i, 12, 6, 7);
    CHECK(!phys_raycast(w, 1,6,7, 1,0,0, 6, ~0u).hit);
    phys_col_capsule(w, i, 1, 2);
    phys_col_offset(w, i, 0, 2, 0);
    PhysRayHit c = phys_raycast(w, 9,8,7, 1,0,0, 6, ~0u);
    CHECK(c.hit && fabsf(c.normal.x + 1) < 1e-5f);
    CHECK(phys_joint_fixed(w, i, i) == -1);
    int another = phys_body_create(w);
    CHECK(phys_joint_fixed(w, i, another) >= 0);
    phys_world_destroy(w);
    return bad != 0;
}
