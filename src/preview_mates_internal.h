/* CAD向けの片側を固定したプレビュー拘束。既存の力学ジョイントと契約を分ける。 */
static int preview_finite_vec(PhysVec3 v) {
    return isfinite(v.x)&&isfinite(v.y)&&isfinite(v.z)&&fabsf(v.x)<=1e6f&&fabsf(v.y)<=1e6f&&fabsf(v.z)<=1e6f;
}
static int preview_valid_rotation(PhysQuat q) {
    return isfinite(q.x)&&isfinite(q.y)&&isfinite(q.z)&&isfinite(q.w)&&
           fabsf(q.x*q.x+q.y*q.y+q.z*q.z+q.w*q.w-1)<1e-3f;
}
static int preview_mate_valid(const PhysWorld* w,const PhysJoint* j) {
    if(!w||!j||!j->active||j->type<PHYS_JOINT_PREVIEW_FIXED||j->type>PHYS_JOINT_PREVIEW_REVOLUTE||
        j->a<0||j->b<0||j->a>=PHYS_MAX_BODIES||j->b>=PHYS_MAX_BODIES)return 0;
    const PhysBody* a=&w->bodies[j->a],*b=&w->bodies[j->b];
    return a->active&&b->active&&a->body_type!=PHYS_BODY_DYNAMIC&&b->body_type==PHYS_BODY_DYNAMIC&&
        !b->freeze_pos&&!b->freeze_rot&&preview_finite_vec(a->pos)&&preview_finite_vec(b->pos)&&
        preview_valid_rotation(a->rot)&&preview_valid_rotation(b->rot)&&
        preview_finite_vec(a->vel)&&preview_finite_vec(a->omega)&&preview_finite_vec(b->vel)&&preview_finite_vec(b->omega);
}
int phys_joint_preview_create(PhysWorld* w,int a,int b,int kind,PhysVec3 pivot,PhysVec3 axis,float min,float max) {
    int slot=alloc_joint(w,a,b);if(slot<0||kind<0||kind>2||!preview_finite_vec(pivot)||
        !preview_finite_vec(axis)||pv3_len(axis)<P_EPS||!(min<=0&&max>=0&&min>=-1e6f&&max<=1e6f)||
        (kind==0&&(min!=0||max!=0))||(kind==2&&(min<-179.999f||max>179.999f)))return -1;
    for(int i=0;i<PHYS_MAX_JOINTS;++i) {
        PhysJoint* j=&w->joints[i];
        /* 1つのdynamic子を複数の射影拘束で奪い合わない。既存の力学jointとの混用も拒否。 */
        if(j->active&&(j->a==b||j->b==b))return -1;
    }
    PhysJoint candidate={0};candidate.a=a;candidate.b=b;candidate.type=(PhysJointType)(PHYS_JOINT_PREVIEW_FIXED+kind);
    candidate.active=1;candidate.min_dist=min;candidate.max_dist=max;candidate.min_angle=min;candidate.max_angle=max;
    if(!preview_mate_valid(w,&candidate))return -1;
    PhysBody* parent=&w->bodies[a],*child=&w->bodies[b];
    candidate.anchor_a=pq_rot(pq_conj(parent->rot),pv3_sub(pivot,parent->pos));
    candidate.anchor_b=pq_rot(pq_conj(child->rot),pv3_sub(pivot,child->pos));
    candidate.axis=pv3_norm(pq_rot(pq_conj(parent->rot),pv3_norm(axis)));
    candidate.preview_ref_rotation=pq_norm(pq_mul(pq_conj(parent->rot),child->rot));
    w->joints[slot]=candidate;return slot;
}
static float preview_mate_coordinate(const PhysJoint* j,const PhysBody* a,const PhysBody* b) {
    if(j->type==PHYS_JOINT_PREVIEW_FIXED)return 0;
    if(j->type==PHYS_JOINT_PREVIEW_SLIDER) {
        PhysVec3 pa=pv3_add(a->pos,pq_rot(a->rot,j->anchor_a));
        PhysVec3 pb=pv3_add(b->pos,pq_rot(b->rot,j->anchor_b));
        return pv3_dot(pv3_sub(pb,pa),pq_rot(a->rot,j->axis));
    }
    /* swing-twist: parentローカルの初期相対姿勢から回転軸成分を取り出す。
     * 180°巻き戻りを跨ぐ連続多回転は扱わない。特異点は直前の座標を保持。 */
    PhysQuat relative=pq_mul(pq_mul(pq_conj(a->rot),b->rot),pq_conj(j->preview_ref_rotation));
    float s=relative.x*j->axis.x+relative.y*j->axis.y+relative.z*j->axis.z;
    if(hypotf(s,relative.w)<P_EPS)return j->preview_coordinate;
    return remainderf(2*atan2f(s,relative.w)*P_RAD2DEG,360.f);
}
static void preview_mate_target(const PhysJoint* j,const PhysBody* a,float coordinate,PhysVec3* pos,PhysQuat* rotation) {
    PhysQuat q=pq_identity();
    if(j->type==PHYS_JOINT_PREVIEW_REVOLUTE) {
        float half=coordinate*P_DEG2RAD*.5f, s=sinf(half);
        q=(PhysQuat){j->axis.x*s,j->axis.y*s,j->axis.z*s,cosf(half)};
    }
    *rotation=pq_norm(pq_mul(pq_mul(a->rot,q),j->preview_ref_rotation));
    PhysVec3 anchor=j->anchor_a;
    if(j->type==PHYS_JOINT_PREVIEW_SLIDER)anchor=pv3_add(anchor,pv3_scale(j->axis,coordinate));
    *pos=pv3_sub(pv3_add(a->pos,pq_rot(a->rot,anchor)),pq_rot(*rotation,j->anchor_b));
}
static int preview_mate_apply(PhysWorld* w,PhysJoint* j,float coordinate,int keep_relative_rate) {
    PhysBody* a=&w->bodies[j->a],*b=&w->bodies[j->b];
    PhysVec3 axis=pq_rot(a->rot,j->axis),old_pos=b->pos; PhysQuat old_rotation=b->rot;
    PhysVec3 base_omega=a->body_type==PHYS_BODY_STATIC?(PhysVec3){0}:a->omega;
    PhysVec3 base_vel=a->body_type==PHYS_BODY_STATIC?(PhysVec3){0}:a->vel;
    PhysVec3 point_a=pv3_add(a->pos,pq_rot(a->rot,j->anchor_a));
    if(j->type==PHYS_JOINT_PREVIEW_SLIDER)point_a=pv3_add(point_a,pv3_scale(axis,coordinate));
    PhysVec3 velocity_a=pv3_add(base_vel,pv3_cross(base_omega,pv3_sub(point_a,a->pos)));
    PhysVec3 velocity_b=pv3_add(b->vel,pv3_cross(b->omega,pq_rot(b->rot,j->anchor_b)));
    float rate=0;
    if(keep_relative_rate&&j->type==PHYS_JOINT_PREVIEW_SLIDER)
        rate=pv3_dot(pv3_sub(velocity_b,velocity_a),axis);
    if(keep_relative_rate&&j->type==PHYS_JOINT_PREVIEW_REVOLUTE)
        rate=pv3_dot(pv3_sub(b->omega,base_omega),axis);
    if((coordinate<=j->min_dist+P_EPS&&rate<0)||(coordinate>=j->max_dist-P_EPS&&rate>0))rate=0;
    PhysVec3 new_pos,new_omega=base_omega,new_vel;PhysQuat new_rot;
    preview_mate_target(j,a,coordinate,&new_pos,&new_rot);
    if(j->type==PHYS_JOINT_PREVIEW_REVOLUTE)new_omega=pv3_add(base_omega,pv3_scale(axis,rate));
    new_vel=pv3_sub(velocity_a,pv3_cross(new_omega,pq_rot(new_rot,j->anchor_b)));
    if(j->type==PHYS_JOINT_PREVIEW_SLIDER)new_vel=pv3_add(new_vel,pv3_scale(axis,rate));
    if(!preview_finite_vec(new_pos)||!preview_valid_rotation(new_rot)||!preview_finite_vec(new_vel)||!preview_finite_vec(new_omega))return 0;
    b->pos=new_pos;b->rot=new_rot;b->omega=new_omega;b->vel=new_vel;
    j->preview_coordinate=coordinate;
    float dot=fabsf(old_rotation.x*b->rot.x+old_rotation.y*b->rot.y+old_rotation.z*b->rot.z+old_rotation.w*b->rot.w);
    if(pv3_len(pv3_sub(b->pos,old_pos))>P_EPS||dot<.999999f||pv3_len(b->vel)>P_EPS||pv3_len(b->omega)>P_EPS){
        b->is_sleeping=0;b->sleep_counter=0;
    }
    compute_aabb(b);return 1;
}
static void preview_mate_step(PhysWorld* w,PhysJoint* j) {
    if(!preview_mate_valid(w,j))return;
    float raw=preview_mate_coordinate(j,&w->bodies[j->a],&w->bodies[j->b]);
    if(!isfinite(raw))return;
    preview_mate_apply(w,j,fclampf(raw,j->min_dist,j->max_dist),1);
}
int phys_joint_preview_pose(PhysWorld* w,int ji,float coordinate) {
    if(!w||ji<0||ji>=PHYS_MAX_JOINTS)return 0;
    PhysJoint* j=&w->joints[ji];
    if(!preview_mate_valid(w,j)||!(coordinate>=j->min_dist&&coordinate<=j->max_dist))return 0;
    return preview_mate_apply(w,j,coordinate,0);
}
int phys_joint_preview_state(PhysWorld* w,int ji,PhysPreviewMateState* out) {
    if(!w||!out||ji<0||ji>=PHYS_MAX_JOINTS)return 0;
    PhysJoint* j=&w->joints[ji];if(!preview_mate_valid(w,j))return 0;
    const PhysBody* a=&w->bodies[j->a],*b=&w->bodies[j->b];
    float raw=preview_mate_coordinate(j,a,b);
    if(!isfinite(raw))return 0;
    float coordinate=fclampf(raw,j->min_dist,j->max_dist);
    PhysVec3 pos;PhysQuat rot;preview_mate_target(j,a,coordinate,&pos,&rot);
    PhysQuat delta=pq_mul(pq_conj(rot),b->rot);
    float angular=2*atan2f(hypotf(hypotf(delta.x,delta.y),delta.z),fabsf(delta.w))*P_RAD2DEG;
    *out=(PhysPreviewMateState){j->type-PHYS_JOINT_PREVIEW_FIXED,coordinate,pv3_len(pv3_sub(b->pos,pos)),angular,
          j->type==PHYS_JOINT_PREVIEW_FIXED?0:coordinate<=j->min_dist+P_EPS?-1:coordinate>=j->max_dist-P_EPS?1:0};
    return 1;
}
