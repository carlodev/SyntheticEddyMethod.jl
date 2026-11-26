function Base.show(io::IO, E::SemEddy)
    print(io, "SemEddy(#", E.eddy_num, ", x = ", E.xᵢ, ", ϵ = ", E.ϵᵢ, ", σ = ", E.σ, ")")
end

function Base.show(io::IO, Vb::VirtualBox)
    print(io, "VirtualBox(N = ", Vb.N, ", σ = ", Vb.σ, ", periodic = ", Vb.periodic, ")")
end

function Base.show(io::IO, ::MIME"text/plain", Vb::VirtualBox)
    println(io, "VirtualBox")
    for f in fieldnames(VirtualBox)
        val = f === :rng ? nameof(typeof(Vb.rng)) : getfield(Vb, f)
        println(io, "  ", f, " = ", val)
    end
end
