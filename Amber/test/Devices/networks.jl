using Amber, Test

@testset "Functional electronic networks" begin
    for (gate,truth) in ((logic_and, (&)), (logic_or,(|)), (logic_nand,(a,b)->!(a&b)),
            (logic_nor,(a,b)->!(a|b)), (logic_xor,xor), (logic_xnor, (a,b)->a==b))
        p = gate(:a,:b,:o,:ref).parameters
        for a in (false,true), b in (false,true)
            @test p.voltage((5a,5b,0,0),0) ≈ 5truth(a,b) atol=1e-8
        end
        x = [2.4,2.52,0.,0.]
        for k in 1:2
            h = zeros(4); h[k]=1e-6
            @test p.gradient(x,0)[k] ≈ (p.voltage(x+h,0)-p.voltage(x-h,0))/2e-6 rtol=1e-6
        end
    end
    @test_throws ArgumentError logic_buffer(:a,:b,:c; width=0)
    @test_throws ArgumentError pi_attenuator(:a,:b,:c; loss_db=-1)
    @test_throws ArgumentError npn_mirror(:a,:b,:c; pmodel=GummelPoonBJT())
    @circuit MatchedPads() begin
        g = ground(); input = node(); a = node(); b = node()
        Vin = voltage_source(input,g; dc=1)
        Pi = pi_attenuator(input,a,g; loss_db=20)
        Tee = t_attenuator(input,b,g; loss_db=20)
        Ra = resistor(a,g; value=50)
        Rb = resistor(b,g; value=50)
    end
    op = operating_point(MatchedPads())
    @test only(voltage(op,:a)) ≈ 0.1V
    @test only(voltage(op,:b)) ≈ 0.1V
    @test only(current(op,:Vin)) ≈ -40mA
    @circuit LogicNetwork() begin
        g = ground(); rail = node(); low = node(); high = node(); select = node()
        supply = battery(rail,g; voltage=5)
        gate = logic_nand(rail,rail,low,g)
        inv = cmos_inverter(low,high,rail,g)
        load = resistor(high,g; value=1e6)
        mux = analog_mux(low,high,rail,select,g)
    end
    op = operating_point(deserialize_circuit(serialize_circuit(LogicNetwork())))
    @test only(voltage(op,:low)) < 1mV
    @test only(voltage(op,:select)) > 4.9V
    @circuit BalancedBridge() begin
        g = ground(); top = node(); a = node(); b = node()
        supply = voltage_source(top,g; dc=1)
        bridge = wheatstone_bridge(top,g,a,b)
    end
    op = operating_point(BalancedBridge())
    @test voltage(op,:a) ≈ voltage(op,:b)
end
