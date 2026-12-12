using Amber, AmberSchematics, LaTeXStrings

@circuit Comparator() begin
    VDD = node(); VSS = ground(); CLK = node()
    VP = node(); VN = node(); BP = node(); BPC = node(); BNC = node(); BN = node(); BT = node()
    FL = node(); FR = node(); T = node(); SL = node(); SR = node()
    AP = node(); AN = node(); QP = node(); QN = node(); XL = node(); XR = node(); K = node()
    M1 = nmos(FL, VP, T, T)
    M2 = nmos(FR, VN, T, T)
    M3 = nmos(T, BT, VSS, VSS)
    M4 = pmos(FL, BP, VDD, VDD)
    M5 = pmos(FR, BP, VDD, VDD)
    M6 = pmos(AN, BPC, FL, FL)
    M7 = pmos(AP, BPC, FR, FR)
    M8 = nmos(AN, BNC, SL, SL)
    M9 = nmos(AP, BNC, SR, SR)
    M10 = nmos(SL, BN, VSS, VSS)
    M11 = nmos(SR, BN, VSS, VSS)
    M12 = nmos(XL, AN, K, K)
    M13 = nmos(XR, AP, K, K)
    M14 = nmos(K, CLK, VSS, VSS)
    M15 = nmos(QP, QN, XL, XL)
    M16 = nmos(QN, QP, XR, XR)
    M17 = pmos(QP, QN, VDD, VDD)
    M18 = pmos(QN, QP, VDD, VDD)
    M19 = pmos(QP, CLK, VDD, VDD)
    M20 = pmos(QN, CLK, VDD, VDD)
    M21 = pmos(XL, CLK, VDD, VDD)
    M22 = pmos(XR, CLK, VDD, VDD)
end

function stage(name, indices, wires, markers)
    devices = [Symbol(:M, i) for i in indices]
    aliases = Dict(:VP => L"V_{\mathrm{in}}^{+}", :VN => L"V_{\mathrm{in}}^{-}",
        :AN => L"A^{-}", :AP => L"A^{+}", :QP => L"Q^{+}", :QN => L"Q^{-}",
        :BP => L"V_{\mathrm{bp}}", :BPC => L"V_{\mathrm{bpc}}", :BNC => L"V_{\mathrm{bnc}}",
        :BN => L"V_{\mathrm{bn}}", :BT => L"V_{\mathrm{tail}}", :VDD => L"V_{\mathrm{DD}}",
        :CLK => L"\mathrm{CLK}", :XL => L"X_L", :XR => L"X_R")
    drawing = schematic(Comparator(); devices, layout = :structure, convention = :analog,
        math_labels = true, wires, bridges = true, net_aliases = aliases, net_markers = markers)
    @assert isempty(layout_report(drawing))
    output = isempty(ARGS) ? pwd() : only(ARGS)
    mkpath(output)
    for ext in ("png","svg","pdf")
        path = joinpath(output, name*"."*ext)
        save_schematic(path,drawing;check_layout=true, compact=true, px_per_unit=2)
    end
end

function link(i,p,j,q,via...)
    Wire((Symbol(:M,i),p),(Symbol(:M,j),q);via)
end

stage("folded", 1:11, [
    link(4,3,5,3,(0,10.5),(9,10.5)),
    link(4,1,6,3),link(5,1,7,3),
    link(4,1,1,1,(0,7.5),(3,7.5)),link(5,1,2,1,(9,7.5),(6,7.5)),
    link(1,3,2,3,(3,4.5),(6,4.5)),link(1,3,3,1,(3,4.5),(4.5,4.5)),
    link(6,1,8,1),link(7,1,9,1),link(8,3,10,1),link(9,3,11,1),
    link(10,3,11,3,(0,-1.5),(9,-1.5)),link(3,3,10,3,(4.5,-1.5),(0,-1.5))
],Dict(:VDD=>(4.5,10.5),:VSS=>(4.5,-1.5),:AN=>(0,4.5),:AP=>(9,4.5)))

stage("strongarm", 12:22, [
    [link(i,3,j,3,(x,10.5),(y,10.5)) for (i,j,x,y) in
        [(21,19,0,3),(19,17,3,6),(17,18,6,10),(18,20,10,13),(20,22,13,16)]]...,
    link(15,2,17,2), link(16,2,18,2),
    link(15,1,16,2,(6,7.2),(8.7,7.2)),
    link(18,1,17,2,(10,7.8),(7.3,7.8)),
    link(17,1,15,1),link(18,1,16,1),link(15,3,12,1),link(16,3,13,1),
    link(19,1,17,1,(3,7.5),(6,7.5)),link(20,1,18,1,(13,7.5),(10,7.5)),
    link(21,1,12,1,(0,4.5),(6,4.5)),link(22,1,13,1,(16,4.5),(10,4.5)),
    link(12,3,13,3,(6,1.5),(10,1.5)),link(12,3,14,1,(6,1.5),(8,1.5))
],Dict(:VDD=>(8,10.5),:VSS=>(8,-1.05),:QP=>(4.5,7.5),:QN=>(11.5,7.5),
    :XL=>(3,4.5),:XR=>(13,4.5)))
