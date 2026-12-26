/* Verify contacts using only the exported C physics API, independently of the
 * language runtime. CHECK is not compiled away by Release builds (-DNDEBUG). */
#include "phys.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int failures;

static void check_near(const char *name, float observed, float target, float tolerance) {
    if (!isfinite(observed) || fabsf(observed - target) > tolerance) {
        fprintf(stderr, "FAIL %s: observed %.6f, expected %.6f +/- %.6f\n",
                name, observed, target, tolerance);
        failures++;
    }
}

static PhysWorld *new_world(void) {
    PhysWorld *w = phys_world_create();
    if (!w) { fputs("failed to allocate physics world\n", stderr); exit(1); }
    phys_set_substeps(w, 4);
    return w;
}

static void advance(PhysWorld *w, int frames, float dt) {
    for (int i = 0; i < frames; ++i) phys_world_step(w, dt);
}

/* Decide the IDs before assigning roles: all dispatch combinations must work
 * in both directions. The slab's upper face is y=0, not its center y=-0.5. */
static void drop_on_slab(PhysColType shape, int reverse, float x, float z) {
    PhysWorld *w = new_world();
    const int first = phys_body_create(w);
    const int second = phys_body_create(w);
    const int floor_id = reverse ? second : first;
    const int body_id = reverse ? first : second;
    phys_col_box(w, floor_id, 10.0f, 0.5f, 10.0f);
    phys_body_set_type(w, floor_id, PHYS_BODY_STATIC);
    phys_body_set_pos(w, floor_id, 0, -0.5f, 0);
    float center_y = 0.4f;
    switch (shape) {
    case PHYS_COL_SPHERE: phys_col_sphere(w, body_id, 0.4f); break;
    case PHYS_COL_BOX: phys_col_box(w, body_id, 0.3f, center_y, 0.3f); break;
    case PHYS_COL_CAPSULE:
        phys_col_capsule(w, body_id, 0.25f, 0.8f);
        center_y = 0.25f + 0.8f * 0.5f;
        break;
    default: abort();
    }
    phys_body_set_pos(w, body_id, x, 3, z);
    advance(w, 180, 1.0f / 60.0f);
    float px, py, pz, vx, vy, vz;
    phys_body_get_pos(w, body_id, &px, &py, &pz);
    phys_body_get_vel(w, body_id, &vx, &vy, &vz);
    char name[100];
    snprintf(name, sizeof name, "shape=%d order=%d rest height", (int)shape, reverse);
    check_near(name, py, center_y, 0.025f);
    snprintf(name, sizeof name, "shape=%d order=%d vertical speed", (int)shape, reverse);
    check_near(name, vy, 0, 0.05f);
    snprintf(name, sizeof name, "shape=%d order=%d lateral drift", (int)shape, reverse);
    check_near(name, hypotf(px-x, pz-z), 0, 0.08f);
    phys_world_destroy(w);
}

/* No drag/gravity: an equal-mass central collision transfers forward
 * momentum, irrespective of shape pair or creation order. */
static void central_collision(PhysColType shape_a, PhysColType shape_b, int reverse) {
    PhysWorld *w = new_world();
    int first = phys_body_create(w), second = phys_body_create(w);
    int a = reverse ? second : first;
    int b = reverse ? first : second;
    int ids[2] = {a,b};
    PhysColType types[2] = {shape_a,shape_b};
    phys_set_gravity(w, 0,0,0);
    for (int i=0; i<2; ++i) {
        if (types[i] == PHYS_COL_SPHERE) phys_col_sphere(w, ids[i], 0.4f);
        else phys_col_capsule(w, ids[i], 0.4f, 0.4f);
        phys_body_set_drag(w, ids[i], 0,0);
        phys_body_set_material(w, ids[i], 0.4f,0,0);
    }
    phys_body_set_pos(w,a,-1,0,0);
    phys_body_set_pos(w,b, 1,0,0);
    phys_body_set_vel(w,a,3,0,0);
    advance(w, 90, 1.0f/120.0f);
    float ax, ay, az, bx, by, bz;
    phys_body_get_vel(w,a,&ax,&ay,&az);
    phys_body_get_vel(w,b,&bx,&by,&bz);
    char name[100];
    snprintf(name,sizeof name,"pair %d/%d order=%d total x momentum",(int)shape_a,(int)shape_b,reverse);
    check_near(name,ax+bx,3,0.025f);
    snprintf(name,sizeof name,"pair %d/%d order=%d transferred x speed",(int)shape_a,(int)shape_b,reverse);
    /* The approximate capsule contact point may add angular velocity; only
       assert forward transfer, not an ideal point-particle coefficient. */
    if (!isfinite(bx) || bx < 0.5f) {
        fprintf(stderr,"FAIL %s: observed %.6f\n",name,bx); ++failures;
    }
    phys_world_destroy(w);
}

int main(void) {
    for (int reverse=0; reverse<=1; ++reverse) {
        drop_on_slab(PHYS_COL_SPHERE, reverse, 0, 0);
        drop_on_slab(PHYS_COL_BOX, reverse, 3, -2);
        drop_on_slab(PHYS_COL_CAPSULE, reverse, -2, 1);
        central_collision(PHYS_COL_SPHERE, PHYS_COL_SPHERE, reverse);
        central_collision(PHYS_COL_SPHERE, PHYS_COL_CAPSULE, reverse);
        central_collision(PHYS_COL_CAPSULE, PHYS_COL_CAPSULE, reverse);
    }
    if (failures) return 1;
    puts("PASS: 12 contact cases (both creation orders)");
    return 0;
}
