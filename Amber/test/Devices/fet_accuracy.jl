using Amber, Test
using Unitful: @u_str

@testset "Generic FET DC reference (ngspice 41)" begin
    # dc.cir, second column of each wrdata file. Compare channel currents
    # with an absolute tolerance for ngspice junction leakage.
    model = Level1MOSFET(threshold_voltage = 0.7, transconductance = 2e-3, channel_length_modulation = 0.02)
    jf = Amber._jfet(:d, :g, :s, 1e-3, -2.0, 0.02, 1.0, 0.0).parameters.current
    for family in ("jfet", "mos")
        expected = parse.(Float64, readlines(joinpath(@__DIR__, "../reference/fet/$family.dat")))
        for (i, ref) in enumerate(expected)
            vd = (i-1)%13 * 0.25
            vg = div(i-1, 13) * 0.5
            value = family == "mos" ? first(Amber._mosfet_channel(model, :nmos, vd, vg, 0.0, 0.0)) :
                jf((vd, vg-2), 0.0)
            @test value ≈ ref atol=2e-14 rtol=1e-9
        end
    end
end

@testset "Charge MOS high fields" begin
    m = ChargeBasedMOSFET(dibl=0.03, saturation_velocity=1e5, mobility_degradation=0.2, length=0.2μm)
    @test_throws ArgumentError ChargeBasedMOSFET(dibl=-1)
    @test_throws ArgumentError ChargeBasedMOSFET(saturation_velocity=-1)
    for t in (250., 350.), v in ([0.,1.,0.,0.], [1.,0.4,0.,0.], [2.,2.,0.,-0.1], [0.,1.4,1.,0.])
        f(x) = mosfet_operating_point(m, :nmos, x...; temperature=t)
        p = f(v)
        @test p.id ≈ -mosfet_operating_point(m,:pmos,(-v)...; temperature=t).id
        @test abs(sum(p.charges)) < 1e-28C
        for (k, derivative) in ((1,p.gds),(2,p.gm),(4,p.gmb))
            h = zeros(4); h[k] = 1e-6
            @test derivative ≈ (f(v+h).id-f(v-h).id)/(2e-6V) rtol=1e-5 atol=1e-12S
            @test p.capacitance_matrix[:,k] ≈ (collect(values(f(v+h).charges))-collect(values(f(v-h).charges)))/(2e-6V) rtol=1e-5 atol=1e-23F
        end
    end
    m0 = ChargeBasedMOSFET(length=0.2μm)
    @test mosfet_operating_point(m,:nmos,2,2,0,0).id < mosfet_operating_point(m0,:nmos,2,2,0,0).id
    @test mosfet_operating_point(m,:nmos,2,0.3,0,0).id > mosfet_operating_point(m0,:nmos,2,0.3,0,0).id
end

@testset "Miller charge and equilibrium JFET noise" begin
    miller = MillerCapacitance(minimum=10pF, maximum=100pF, width=0.5V)
    law = Amber._miller_law(miller)
    for x in (-1000., -1., 0., 1., 1000.)
        @test law.slope(x,300) ≈ (law.value(x+1e-5,300)-law.value(x-1e-5,300))/2e-5 rtol=1e-6
    end
    @circuit MillerTest(; miller) begin
        g = ground(); d = node(); gate = node()
        D = voltage_source(d,g; dc=1)
        G = voltage_source(gate,g; dc=1,ac=1)
        M = power_nmos(d,gate,g; model=ChargeBasedMOSFET(), miller)
    end
    c = MillerTest(; miller)
    @test current(small_signal(c,[1e6]),:G) ≈ current(small_signal(deserialize_circuit(serialize_circuit(c)),[1e6]),:G)
    @circuit JNoise() begin
        g = ground(); d = node()
        J = njfet(d,g,g)
        R = resistor(d,g; value=1000)
    end
    result = noise(JNoise(), [1000.]; output=voltage(:d))
    j = only(filter(x -> x.component == :J, result.contributions))
    @test only(j.output_psd) ≈ 4*1.380649e-23*300*1e-3*500^2 rtol=1e-5
end

@testset "FET noise limits" begin
    @circuit MOSNoise(; model) begin
        g = ground(); d = node(); gate = node()
        G = voltage_source(gate,g; dc=1.7)
        M = nmos(d,gate,g,g; model)
        R = resistor(d,g; value=1000)
    end
    r = noise(MOSNoise(model=Level1MOSFET()), [1000.]; output=voltage(:d))
    @test only(noise_psd(r)) ≈ 4*1.380649e-23*300*500*V^2/Hz
    model = ChargeBasedMOSFET(drain_area=1e-10, source_area=2e-10)
    r = noise(MOSNoise(;model), [1000.]; output=voltage(:d))
    @test any(c -> c.source == Symbol("M.drain_junction") && only(c.output_psd)>0, r.contributions)
end

@testset "Single-device thermal balance" begin
    m = ChargeBasedMOSFET(width=1e-3)
    hot = self_heated_operating_point(m,:nmos,2,2,0,0; thermal_resistance=100K/u"W")
    @test hot.temperature > 300K
    @test hot.temperature ≈ 300K + hot.power*100K/u"W" atol=1e-6K
    @test hot.point.id < mosfet_operating_point(m,:nmos,2,2,0,0).id
    @test_throws ArgumentError self_heated_operating_point(m,:nmos,2,2,0,0; thermal_resistance=1e6)
end

@testset "JFET source degeneration and flicker noise" begin
    @circuit DegeneratedJFET(; rs) begin
        g = ground(); drain = node(); rail = node()
        supply = voltage_source(rail,g; dc=5)
        load = resistor(rail,drain; value=1000)
        J = njfet(drain,g,g; source_resistance=rs, flicker_coefficient=1e-10)
    end
    c = DegeneratedJFET(rs=1kΩ)
    @test only(current(operating_point(c),:J)) < only(current(operating_point(DegeneratedJFET(rs=0)),:J))
    r = noise(c,[1.,10.]; output=voltage(:drain))
    psd = only(filter(x -> x.source == Symbol("J.channel_flicker"), r.contributions)).output_psd
    @test psd[1] ≈ 10psd[2] rtol=1e-6
end

@testset "JFET small-signal terminal currents (ngspice 41)" begin
    @circuit FETReferenceAC() begin
        g = ground(); d = node(); gate = node()
        VD = voltage_source(d,g; dc=3)
        VG = voltage_source(gate,g; dc=-0.5, ac=1)
        J = njfet(d,gate,g; channel_length_modulation=0.02,
            gate_source=JunctionDiode(saturation_current=1e-18,ideality=1.0,junction_capacitance=2pF),
            gate_drain=JunctionDiode(saturation_current=1e-18,ideality=1.0,junction_capacitance=1pF))
    end
    rows = [parse.(Float64,split(line)) for line in eachline(joinpath(@__DIR__, "../reference/fet/jfet_ac.dat"))]
    ac = small_signal(FETReferenceAC(), first.(rows); temperature=300.15)
    for (i, (_,gr,gi,dr,di)) in enumerate(rows)
        @test current(ac,:VG)[i] ≈ complex(gr,gi)*A rtol=1e-7 atol=1e-16A
        @test current(ac,:VD)[i] ≈ complex(dr,di)*A rtol=1e-7 atol=1e-16A
    end
end
