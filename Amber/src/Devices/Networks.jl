# Functional blocks use the same serializable value/gradient pair as CatalogLaw.
const _BINARY_LOGIC = (:logic_and, :logic_or, :logic_nand, :logic_nor, :logic_xor, :logic_xnor)
const _UNARY_LOGIC = (:logic_buffer, :logic_inverter)
function _logic_level(v, threshold, width)
    z = tanh((v - threshold) / width)
    return (1 + z)/2, (1 - z*z)/(2width)
end
function _logic_output(kind, v, p)
    low, high, threshold, width = p
    a, da = _logic_level(v[1], threshold, width)
    b, db = _logic_level(v[2], threshold, width)
    y, ga, gb = if kind in _UNARY_LOGIC
        a, da, 0.0
    elseif kind in (:logic_and, :logic_nand)
        a*b, da*b, a*db
    elseif kind in (:logic_or, :logic_nor)
        a+b-a*b, da*(1-b), db*(1-a)
    else
        a+b-2a*b, da*(1-2b), db*(1-2a)
    end
    invert = kind in (:logic_inverter, :logic_nand, :logic_nor, :logic_xnor)
    scale = invert ? low-high : high-low
    return (invert ? high : low) + scale*y, (scale*ga, scale*gb, 0.0, 0.0)
end

function _logic_gate(kind, controls, out, ref; low=0.0, high=5.0, threshold=nothing, width=0.1)
    lo, hi, w = map(x -> _si_value(x, Unitful.V), (low, high, width))
    mid = isnothing(threshold) ? (lo+hi)/2 : _si_value(threshold, Unitful.V)
    all(isfinite, (lo, hi, mid, w)) && lo < mid < hi && w > 0 ||
        throw(ArgumentError("logic requires low < threshold < high and positive width"))
    return _catalog_source(kind, controls, out, ref, (lo, hi, mid, w); voltage=true)
end
for kind in _BINARY_LOGIC
    @eval $kind(a,b,out,ref; kw...) = _logic_gate($(QuoteNode(kind)), ((a,ref),(b,ref)), out, ref; kw...)
end
for kind in _UNARY_LOGIC
    @eval $kind(input,out,ref; kw...) = _logic_gate($(QuoteNode(kind)), ((input,ref),), out, ref; kw...)
end

function _signal_block(kind, v, p)
    a, b, control = v[1], v[2], v[3]
    if kind === :analog_mux
        fraction, slope = _logic_level(control, p...)
        return a + (b-a)*fraction, (1-fraction, fraction, (b-a)*slope, 0.0)
    elseif kind === :precision_rectifier
        radius = sqrt(a*a+p[1]^2)
        return radius-p[1], (a/radius, 0.0, 0.0, 0.0)
    elseif kind === :constant_power_load
        denom = a*a + p[2]^2
        return p[1]*a/denom, (p[1]*(p[2]^2-a*a)/denom^2, 0.0, 0.0, 0.0)
    elseif kind === :current_limiter
        z = tanh(a/(p[1]*p[2]))
        return p[1]*z, ((1-z*z)/p[2], 0.0, 0.0, 0.0)
    end
    error("unrecognized signal block $kind")
end

function analog_mux(a,b,select,out,ref; threshold=2.5, width=0.1)
    mid = _si_value(threshold, Unitful.V)
    isfinite(mid) || throw(ArgumentError("threshold must be finite"))
    w = _positive(:width, _si_value(width, Unitful.V))
    return _catalog_source(:analog_mux, ((a,ref),(b,ref),(select,ref)), out,ref,(mid,w); voltage=true)
end
function precision_rectifier(input,out,ref; smoothing=1e-6)
    w = _positive(:smoothing, _si_value(smoothing,Unitful.V))
    return _catalog_source(:precision_rectifier, ((input,ref),),out,ref,(w,); voltage=true)
end
function constant_power_load(a,b; power=1.0, knee=0.1)
    watts = _positive(:power, _si_value(power,Unitful.W))
    k = _positive(:knee, _si_value(knee,Unitful.V))
    return _catalog_source(:constant_power_load, ((a,b),),a,b,(watts,k))
end
function current_limiter(a,b; limit=0.1, resistance=1.0)
    lim = _positive(:limit, _si_value(limit,Unitful.A))
    r = _positive(:resistance, _si_value(resistance,Unitful.Ω))
    return _catalog_source(:current_limiter, ((a,b),),a,b,(lim,r))
end

function varicap(a,b; capacitance=30e-12, potential=0.7, grading=0.5)
    c = _positive(:capacitance, _si_value(capacitance,Unitful.F))
    v = _positive(:potential, _si_value(potential,Unitful.V))
    0 <= grading < 1 || throw(ArgumentError("grading must be in [0,1)"))
    return diode(a,b; model=JunctionDiode(junction_capacitance=c, junction_potential=v, grading_coefficient=grading))
end

const _PAIR_KINDS = (:npn_darlington, :pnp_darlington, :npn_mirror, :pnp_mirror,
    :npn_differential_pair, :pnp_differential_pair, :nmos_mirror, :pmos_mirror,
    :nmos_differential_pair, :pmos_differential_pair, :cmos_inverter, :transmission_gate)
const _NETWORK_KINDS = (_PAIR_KINDS..., :wheatstone_bridge, :pi_attenuator, :t_attenuator,
    :ferrite_bead, :supercapacitor, :bidirectional_tvs, :three_phase_bridge)
for kind in _NETWORK_KINDS
    _COMPONENT_KEYWORDS[kind] = (:config,)
end

for kind in _PAIR_KINDS
    count = kind in (:cmos_inverter, :transmission_gate) ? (kind === :cmos_inverter ? 4 : 6) :
        endswith(string(kind), "pair") ? 5 : 3
    @eval function $kind(nodes...; nmodel=nothing, pmodel=nothing)
        length(nodes) == $count || throw(ArgumentError("wrong number of transistor network pins"))
        return _pair_draft($(QuoteNode(kind)), nodes, nmodel, pmodel)
    end
end
function _pair_draft(kind, nodes, nmodel, pmodel)
    mixed = kind in (:cmos_inverter, :transmission_gate)
    bipolar = startswith(string(kind), "npn") || startswith(string(kind), "pnp")
    default = bipolar ? GummelPoonBJT() : Level1MOSFET()
    if !mixed
        positive = startswith(string(kind), "p")
        isnothing(positive ? nmodel : pmodel) || throw(ArgumentError("wrong model polarity for $kind"))
    end
    config = (n=something(nmodel,default), p=something(pmodel,default))
    expected = bipolar ? GummelPoonBJT : Union{Level1MOSFET,ChargeBasedMOSFET}
    all(m -> m isa expected, config) || throw(ArgumentError("incompatible transistor model"))
    return _component(kind,nodes...; config)
end

function wheatstone_bridge(top,bottom,left,right; resistances=(1000.,1000.,1000.,1000.))
    length(resistances) == 4 || throw(ArgumentError("bridge requires four resistances"))
    config = map(r -> _positive(:resistance,_si_value(r,Unitful.Ω)), Tuple(resistances))
    return _component(:wheatstone_bridge,top,bottom,left,right; config)
end
for kind in (:pi_attenuator,:t_attenuator)
    @eval function $kind(input,out,ref; impedance=50.0, loss_db=6.0)
        z = _positive(:impedance,_si_value(impedance,Unitful.Ω))
        ratio = 10.0^(_positive(:loss_db,loss_db)/20)
        1 < ratio < Inf || throw(ArgumentError("unrepresentable attenuation"))
        return _component($(QuoteNode(kind)),input,out,ref; config=(z,ratio))
    end
end
function ferrite_bead(a,b; resistance=0.05, inductance=1e-6, loss=600.0, capacitance=1e-12)
    config = (_positive(:resistance,_si_value(resistance,Unitful.Ω)), _positive(:inductance,_si_value(inductance,Unitful.H)),
        _positive(:loss,_si_value(loss,Unitful.Ω)), _positive(:capacitance,_si_value(capacitance,Unitful.F)))
    return _component(:ferrite_bead,a,b; config)
end
function supercapacitor(a,b; capacitance=1.0, esr=0.1, leakage=1e5)
    config = (_positive(:capacitance,_si_value(capacitance,Unitful.F)), _positive(:esr,_si_value(esr,Unitful.Ω)),
        _positive(:leakage,_si_value(leakage,Unitful.Ω)))
    return _component(:supercapacitor,a,b; config)
end
function battery(a,b; voltage=3.7, resistance=0.1)
    return voltage_source(a,b; dc=_positive(:voltage,_si_value(voltage,Unitful.V)),
        series_resistance=_positive(:resistance,_si_value(resistance,Unitful.Ω)))
end
function bidirectional_tvs(a,b; breakdown_voltage=12.0, breakdown_current=1e-3)
    config = (_positive(:breakdown_voltage,_si_value(breakdown_voltage,Unitful.V)),
        _positive(:breakdown_current,_si_value(breakdown_current,Unitful.A)))
    return _component(:bidirectional_tvs,a,b; config)
end
three_phase_bridge(a,b,c,plus,minus; model=JunctionDiode()) =
    _component(:three_phase_bridge,a,b,c,plus,minus; config=model)

function _add_network(kind, q, p, add, hidden)
    if kind === :cmos_inverter
        input,out,vdd,vss = q
        add(pmos(out,input,vdd,vdd; model=p.p),"pullup")
        return add(nmos(out,input,vss,vss; model=p.n),"")
    elseif kind === :transmission_gate
        a,b,en,enbar,vdd,vss = q
        add(pmos(a,enbar,b,vdd; model=p.p),"pmos")
        return add(nmos(a,en,b,vss; model=p.n),"")
    elseif kind in _PAIR_KINDS
        positive = startswith(string(kind),"p")
        model = positive ? p.p : p.n
        bjt = positive ? pnp : npn
        mos = positive ? pmos : nmos
        device(c,b,e) = model isa GummelPoonBJT ? bjt(c,b,e; model) : mos(c,b,e,e; model)
        if kind in (:npn_darlington,:pnp_darlington)
            c,b,e = q
            middle = hidden("__base")
            add(device(c,b,middle),"driver")
            return add(device(c,middle,e),"")
        elseif endswith(string(kind), "mirror")
            ref,out,common = q
            add(device(ref,ref,common),"reference")
            return add(device(out,ref,common),"")
        end
        a,b,left,right,tail = q
        add(device(right,b,tail),"right")
        return add(device(left,a,tail),"")
    elseif kind === :wheatstone_bridge
        top,bottom,left,right = q
        add(resistor(left,bottom; value=p[2]),"lower_left")
        add(resistor(top,right; value=p[3]),"upper_right")
        add(resistor(right,bottom; value=p[4]),"lower_right")
        return add(resistor(top,left; value=p[1]),"")
    elseif kind in (:pi_attenuator,:t_attenuator)
        input,out,ref = q
        z,k = p
        if kind === :pi_attenuator
            shunt = z*(k+1)/(k-1)
            add(resistor(input,ref; value=shunt),"input")
            add(resistor(out,ref; value=shunt),"output")
            return add(resistor(input,out; value=z*(k-inv(k))/2),"")
        end
        x = hidden("__tap")
        arm = z*(k-1)/(k+1)
        add(resistor(x,ref; value=2z/(k-inv(k))),"shunt")
        add(resistor(x,out; value=arm),"output")
        return add(resistor(input,x; value=arm),"")
    elseif kind === :ferrite_bead
        x = hidden("__core")
        add(inductor(x,q[2]; value=p[2]),"winding")
        add(resistor(x,q[2]; value=p[3]),"loss")
        add(capacitor(x,q[2]; value=p[4]),"parasitic")
        return add(resistor(q[1],x; value=p[1]),"")
    elseif kind === :supercapacitor
        x = hidden("__plate")
        add(capacitor(x,q[2]; value=p[1]),"storage")
        add(resistor(x,q[2]; value=p[3]),"leakage")
        return add(resistor(q[1],x; value=p[2]),"")
    elseif kind === :bidirectional_tvs
        x = hidden("__common")
        add(zener(q[2],x; breakdown_voltage=p[1],breakdown_current=p[2]),"reverse")
        return add(zener(q[1],x; breakdown_voltage=p[1],breakdown_current=p[2]),"")
    elseif kind === :three_phase_bridge
        for i in 1:3
            add(diode(q[5],q[i]; model=p),"lower$i")
            i == 1 || add(diode(q[i],q[4]; model=p),"upper$i")
        end
        return add(diode(q[1],q[4]; model=p),"")
    end
    error("unrecognized network $kind")
end
