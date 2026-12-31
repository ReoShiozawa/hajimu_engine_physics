#include "phys.h"
#include <math.h>
#include <stdio.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"line %d: %s\n",__LINE__,#x);++failures;}}while(0)
static void steps(PhysWorld* w,int n) {for(int i=0;i<n;++i)phys_world_step(w,1.f/120.f);}
static int make_body(PhysWorld* w,int type,float x,float y,float z) {
    int b=phys_body_create(w);phys_body_set_type(w,b,(PhysBodyType)type);phys_body_set_pos(w,b,x,y,z);
    phys_body_set_drag(w,b,0,0);phys_col_sphere(w,b,.1f);phys_body_set_trigger(w,b,1);return b;
}
int main(void) {
    int failures=0;
    PhysWorld* w=phys_world_create();if(!w)return 2;phys_set_gravity(w,0,0,0);
    int parent=make_body(w,PHYS_BODY_STATIC,0,0,0),slider=make_body(w,PHYS_BODY_DYNAMIC,1,0,0);
    int j=phys_joint_preview_create(w,parent,slider,1,(PhysVec3){1,0,0},(PhysVec3){1,0,0},-1,2);
    CHECK(j>=0);
    CHECK(phys_joint_preview_create(w,parent,slider,1,(PhysVec3){1,0,0},(PhysVec3){1,0,0},-1,2)==-1);
    CHECK(phys_joint_fixed(w,parent,slider)==-1);
    CHECK(!phys_joint_preview_pose(w,j,2.5f));CHECK(!phys_joint_preview_pose(w,j,NAN));
    CHECK(phys_joint_preview_pose(w,j,.75f));
    float x,y,z;phys_body_get_pos(w,slider,&x,&y,&z);CHECK(fabsf(x-1.75f)<1e-6f&&y==0&&z==0);
    phys_body_set_vel(w,slider,10,4,-2);phys_body_set_omega(w,slider,1,2,3);steps(w,120);
    PhysPreviewMateState s;CHECK(phys_joint_preview_state(w,j,&s)&&fabsf(s.coordinate-2)<1e-5f&&s.at_limit==1);
    CHECK(s.linear_residual<1e-6f&&s.angular_residual_deg<1e-4f);
    phys_body_get_pos(w,slider,&x,&y,&z);CHECK(fabsf(x-3)<1e-5f&&fabsf(y)<1e-5f&&fabsf(z)<1e-5f);
    phys_body_get_vel(w,slider,&x,&y,&z);CHECK(fabsf(x)<1e-4f&&fabsf(y)<1e-4f&&fabsf(z)<1e-4f);
    /* 移動する基準に追従。同じ局所距離は維持する。 */
    phys_body_set_pos(w,parent,0,5,0);steps(w,1);phys_body_get_pos(w,slider,&x,&y,&z);
    CHECK(fabsf(x-3)<1e-5f&&fabsf(y-5)<1e-5f);
    int obstacle=make_body(w,PHYS_BODY_STATIC,3,5,0);PhysContact c;
    CHECK(phys_preview_pair_now(w,obstacle,slider,&c)==1&&fabsf(c.depth-.2f)<1e-5f);
    phys_body_set_pos(w,obstacle,100,100,100);
    CHECK(phys_preview_pair_now(w,obstacle,slider,&c)==0);
    CHECK(phys_preview_pair_now(w,slider,slider,&c)==-1);
    phys_joint_destroy(w,j);CHECK(!phys_joint_preview_state(w,j,&s));

    int hub=make_body(w,PHYS_BODY_STATIC,0,0,0),arm=make_body(w,PHYS_BODY_DYNAMIC,1,0,0);
    j=phys_joint_preview_create(w,hub,arm,2,(PhysVec3){0,0,0},(PhysVec3){0,0,2},-45,45);CHECK(j>=0);
    CHECK(phys_joint_preview_pose(w,j,-30));
    phys_body_get_pos(w,arm,&x,&y,&z);CHECK(fabsf(x-.8660254f)<1e-5f&&fabsf(y+.5f)<1e-5f);
    phys_body_set_omega(w,arm,2,3,5);steps(w,240);
    CHECK(phys_joint_preview_state(w,j,&s)&&fabsf(s.coordinate-45)<1e-3f&&s.at_limit==1);
    phys_body_get_pos(w,arm,&x,&y,&z);CHECK(fabsf(x-.7071068f)<1e-4f&&fabsf(y-.7071068f)<1e-4f&&fabsf(z)<1e-4f);
    CHECK(s.linear_residual<1e-5f&&s.angular_residual_deg<1e-3f);
    phys_body_destroy(w,arm);CHECK(!phys_joint_preview_state(w,j,&s));
    /* 固定mateは作成時の相対位置と相対姿勢を残す。 */
    int mount=make_body(w,PHYS_BODY_KINEMATIC,0,0,0),part=make_body(w,PHYS_BODY_DYNAMIC,2,0,0);
    j=phys_joint_preview_create(w,mount,part,0,(PhysVec3){0,0,0},(PhysVec3){0,0,1},0,0);CHECK(j>=0);
    phys_body_set_rot_euler(w,mount,0,0,90);phys_body_set_pos(w,mount,10,0,0);steps(w,1);
    phys_body_get_pos(w,part,&x,&y,&z);CHECK(fabsf(x-10)<1e-4f&&fabsf(y-2)<1e-4f);
    CHECK(phys_joint_preview_state(w,j,&s)&&s.linear_residual<1e-5f&&s.angular_residual_deg<1e-3f);
    phys_body_set_type(w,mount,PHYS_BODY_DYNAMIC);CHECK(!phys_joint_preview_state(w,j,&s));
    phys_world_destroy(w);return failures!=0;
}
