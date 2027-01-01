"""Native plugin round trip vs independent rigid rotation, without driving a CAD model."""
import json,math,os,subprocess,tempfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
radius=30
if os.environ.get("NEUTRAL_HJM"):
    m=json.loads(Path(os.environ["NEUTRAL_HJM"]).read_text())
    assert m["units"]=="mm" and m["objects"][0]["features"][0]["op"]=="box"
    radius=m["objects"][0]["features"][0]["size"][2]
angles=[-45,-30,-15,0,15,30,45]
template="""
P["物理ワールド作成"]()
P["重力設定"](0,0,0)
var base=P["剛体作成"]()
var arm=P["剛体作成"]()
P["剛体タイプ設定"](base,2)
P["位置設定"](arm,RADIUS,0,0)
var j=P["プレビュー拘束作成"](base,arm,2,0,0,0,0,0,1,-45,45)
var binding=A["bind_cad_preview"](P,"display-arm",12,j,UNIT)
for angle in ANGLES:
    P["プレビュー拘束座標"](j,angle)
    print(json_encode(A["read_cad_preview"](P,binding,"display-arm",12)))
end
print(json_encode(A["read_cad_preview"](P,binding,"wrong",12)))
print(json_encode(A["read_cad_preview"](P,binding,"display-arm",13)))
P["ジョイント削除"](j)
var j2=P["プレビュー拘束作成"](base,arm,0,0,0,0,0,0,1,0,0)
print(j==j2)
print(json_encode(A["read_cad_preview"](P,binding,"display-arm",12)))
P["物理ワールド削除"]()
P["物理ワールド作成"]()
var b2=P["剛体作成"]()
var a2=P["剛体作成"]()
P["剛体タイプ設定"](b2,2)
var j3=P["プレビュー拘束作成"](b2,a2,1,0,0,0,1,0,0,0,RADIUS)
print(j==j3)
print(json_encode(A["read_cad_preview"](P,binding,"display-arm",12)))
var binding2=A["bind_cad_preview"](P,"new",1,j3,UNIT)
P["プレビュー拘束座標"](j3,RADIUS)
print(json_encode(A["read_cad_preview"](P,binding2,"new",1)))
P["物理ワールド削除"]()
"""
for unit,factor in [("mm",1),("m",1000)]:
    src='取り込む '+json.dumps(str(root/"build/engine_physics.hjp"))+' として P\n取り込む '+json.dumps(str(root/"cad_preview.jp"))+' として A\n'
    src+=template.replace("ANGLES",str(angles)).replace("UNIT",json.dumps(unit)).replace("RADIUS",str(radius/factor))
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/"test.jp";p.write_text(src);lines=subprocess.check_output([os.environ["HAJIMU"],str(p)],text=True).splitlines()
    for angle,l in zip(angles,lines):
        d=json.loads(l)["frame"];t=math.radians(angle)
        assert d["scope"]=="approximate-visual-preview" and d["coordinateUnit"]=="deg"
        assert math.dist(d["positionMM"],[radius*math.cos(t),radius*math.sin(t),0])<1e-4
        x,y,z,w=d["rotationXYZW"]
        assert abs(x)+abs(y)<1e-6 and math.dist((z,w),(math.sin(t/2),math.cos(t/2)))<2e-6
        assert abs(d["coordinate"]-angle)<1e-4 and d["positionResidualMM"]<1e-4
    rest=lines[len(angles):]
    assert rest[2] in ("true","真") and rest[4] in ("true","真"),"Must exercise reuse of exact same slot"
    for index in [0,1,3,5]: assert json.loads(rest[index])["frame"] is None
    new=json.loads(rest[6])["frame"]
    assert new["coordinateUnit"]=="mm" and abs(new["coordinate"]-radius)<1e-5 and abs(new["positionMM"][0]-radius)<1e-5
print("PASS: 14 actual hinge/quaternion frames, two slider translations, 8 refused states including pooled IDs, both scene units.")
