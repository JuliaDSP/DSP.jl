# The periodogram module contains functions which compute non-parametric
# estimates of the periodogram P[s] of a signal s.
module Periodograms
using LinearAlgebra: mul!
using ..Util, ..Windows
using Statistics: mean!
export arraysplit, nextfastfft, periodogram,
       WelchConfig, welch_pgram, welch_pgram!,
       spectrogram, power, freq, Fpval, stft,
       MTConfig, mt_pgram, mt_pgram!,
       MTSpectrogramConfig, mt_spectrogram, mt_spectrogram!,
       MTCrossSpectraConfig, mt_cross_power_spectra, mt_cross_power_spectra!,
       MTCoherenceConfig, mt_coherence, mt_coherence!,
       coherence
import ..DSP: allocate_output
using FFTW

## ARRAY SPLITTER
"""
    ArraySplit{T<:AbstractVector,S,W} <: AbstractVector{Vector{S}}

ArraySplit object with fields
- `s::T`
- `buf::Vector{S}`
- `n::Int`
- `noverlap::Int`
- `window::W`
- `k::Int`
where `buf`: buffer, `k`: number of split arrays, and `s`, `n`, `noverlap`, `window` are
as per arguments in [`arraysplit`](@ref).
"""
struct ArraySplit{T<:AbstractVector,S,W} <: AbstractVector{Vector{S}}
    s::T
    buf::Vector{S}
    n::Int
    noverlap::Int
    window::W
    k::Int

    function ArraySplit{Ti,Si,Wi}(s, n, noverlap, nfft, window;
        buffer::Vector{Si}=zeros(Si, max(nfft, 0))) where {Ti<:AbstractVector,Si,Wi}

        # n = noverlap is a problem - the algorithm will not terminate.
        (0 ≤ noverlap < n) || throw(DomainError((; noverlap, n), "noverlap must be between zero and n"))
        nfft >= n || throw(DomainError((; nfft, n), "nfft must be >= n"))
        length(buffer) == nfft ||
            throw(ArgumentError(lazy"buffer length ($(length(buffer))) must equal `nfft` ($nfft)"))

        new{Ti,Si,Wi}(s, buffer, n, noverlap, window, length(s) >= n ? div((length(s) - n),
            n - noverlap) + 1 : 0)
    end
end
ArraySplit(s::T, n, noverlap, nfft, window::W; kwargs...) where {S,T<:AbstractVector{S},W} =
    ArraySplit{T,fftintype(S),W}(s, n, noverlap, nfft, window; kwargs...)

function Base.getindex(x::ArraySplit{T,S,Nothing} where {T<:AbstractVector,S}, i::Int)
    @boundscheck (1 <= i <= x.k) || throw(BoundsError(x, i))
    copyto!(x.buf, 1, x.s, (i - 1) * (x.n - x.noverlap) + firstindex(x.s), x.n)
end
function Base.getindex(x::ArraySplit, i::Int)
    @boundscheck (1 <= i <= x.k) || throw(BoundsError(x, i))
    offset = (i - 1) * (x.n - x.noverlap) + firstindex(x.s) - 1
    window = x.window
    for i = 1:x.n
        @inbounds x.buf[i] = x.s[offset+i] * window[i]
    end
    x.buf
end

Base.IndexStyle(::ArraySplit) = IndexLinear()
Base.iterate(x::ArraySplit, i::Int = 1) = (i > x.k ? nothing : (x[i], i+1))
Base.size(x::ArraySplit) = (x.k,)

"""
    arraysplit(s, n, noverlap, nfft=n, window=nothing; buffer=zeros(eltype(s), nfft))

Split an array `s` into arrays of length `n` with overlapping regions
of length `noverlap`.

# Arguments
- `s`: Input array.
- `n`: Specifies the required subarray length (`n ≤ length(s)`).
- `noverlap`: Number of overlapping elements between subarrays.
- `nfft`: Specifies the length of the split arrays. If `length(s)` < `nfft`, then the
    input is padded with zeros.
- `window`: An optional scaling vector to be applied to the split arrays.
- `buffer`: An optional buffer of length `nfft`. Iterating or indexing the returned
    AbstractVector always yields the same Vector with different contents. The last result
    after iteration or indexing calls is stored into buffer.

# Returns
An [`ArraySplit`](@ref) object with split subarrays.

If the length of the input array is not evenly divisible by the block size
(i.e. if `length(s) % n != 0`), this function will discard the last block (i.e.
the last elements that do not form a full `n` size block will be discarded.)

# Examples
```jldoctest
julia> arraysplit([0.1, 0.2, 0.3, 0.4, 0.5], 3, 1)
2-element DSP.Periodograms.ArraySplit{Vector{Float64}, Float64, Nothing}:
 [0.1, 0.2, 0.3]
 [0.3, 0.4, 0.5]

julia> arraysplit([0.1, 0.2, 0.3, 0.4, 0.5], 3, 2, 8)
3-element DSP.Periodograms.ArraySplit{Vector{Float64}, Float64, Nothing}:
 [0.1, 0.2, 0.3, 0.0, 0.0, 0.0, 0.0, 0.0]
 [0.2, 0.3, 0.4, 0.0, 0.0, 0.0, 0.0, 0.0]
 [0.3, 0.4, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0]

julia> arraysplit([0.1, 0.2, 0.3, 0.4, 0.5], 3, 1, 3, [1, 2, 1])
2-element DSP.Periodograms.ArraySplit{Vector{Float64}, Float64, Vector{Int64}}:
 [0.1, 0.4, 0.3]
 [0.3, 0.8, 0.5]
```
arraysplit function with buffer
```jldoctest
julia> x = [1, 2, 3, 4, 5];

julia> sub_arr, n_overlap, nfft = 3, 1, 3;

julia> x_split = arraysplit(x, sub_arr, n_overlap, nfft, nothing; buffer=zeros(nfft));

julia> x_split[2]   # Returns AbstractVector result and stores it in ArraySplit.buf and buffer
3-element Vector{Float64}:
 3.0
 4.0
 5.0

julia> x_split.buf  # Returns stored results from previous x_split[2] call
3-element Vector{Float64}:
 3.0
 4.0
 5.0
```
"""
arraysplit(s, n, noverlap, nfft=n, window=nothing; kwargs...) = ArraySplit(s, n, noverlap, nfft, window; kwargs...)

## Make collect() return the correct split arrays rather than repeats of the last computed copy
Base.collect(x::ArraySplit) = collect(copy(a) for a in x)

## UTILITY FUNCTIONS

# Convert the output of an FFT to a PSD and add it to out
function fft2pow!(out::AbstractVecOrMat{T}, s_fft::AbstractVector{Complex{T}}, nfft::Int, r::Real, onesided::Bool, offset::Int=0) where T
    m1 = convert(T, 1/r)
    n = length(s_fft)
    if onesided
        m2 = convert(T, 2/r)
        out[offset+1] = muladd(abs2(s_fft[1]), m1, out[offset+1])
        for i = 2:n-1
            @inbounds out[offset+i] = muladd(abs2(s_fft[i]), m2, out[offset+i])
        end
        out[offset+n] = muladd(abs2(s_fft[end]), ifelse(iseven(nfft), m1, m2), out[offset+n])
    else
        if n == nfft
            for i in eachindex(s_fft)
                @inbounds out[offset+i] = muladd(abs2(s_fft[i]), m1, out[offset+i])
            end
        else
            # Convert real FFT to two-sided
            out[offset+1] = muladd(abs2(s_fft[1]), m1, out[offset+1])
            @inbounds for i = 2:n-1
                k = abs2(s_fft[i])
                out[offset+i] = muladd(k, m1, out[offset+i])
                out[offset+nfft-i+2] = muladd(k, m1, out[offset+nfft-i+2])
            end
            out[offset+n] = muladd(abs2(s_fft[n]), m1, out[offset+n])
            if isodd(nfft)
                out[offset+n+1] = muladd(abs2(s_fft[n]), m1, out[offset+n+1])
            end
        end
    end
    out
end

# Convert the output of a 2-d FFT to a 2-d PSD and add it to out
function fft2pow2!(out::Matrix{T}, s_fft::Matrix{Complex{T}}, r::Real) where T
    m1 = convert(T, 1/r)
    for i in eachindex(out, s_fft)
        @inbounds out[i] = abs2(s_fft[i]) * m1
    end
    out
end
# Convert the output of a 2-d FFT to a radial PSD and add it to out
function fft2pow2radial!(out::Vector{T}, s_fft::Matrix{Complex{T}}, n1::Int, n2::Int, r::Real, ptype::Int) where T
    nmin = min(n1, n2)
    n1max = n1 >> 1 + 1  # since rfft is used
    n1max != size(s_fft, 1) && throw(ArgumentError("fft size incorrect"))
    m1 = convert(T, 1/r)
    m2 = convert(T, 2/r)
    wavenum = 0             # wavenumber index
    kmax = length(out)      # the highest wavenumber
    wc = zeros(Int, kmax)   # wave count for radial average
    if n1 == nmin           # scale the wavevector for non-square s_fft
        c2 = n1/n2
        c1 = one(c2)
    else
        c1 = n2/n1
        c2 = one(c1)
    end
    d1, d2 = iseven(n1) ? (m1, 1) : (m2, 2)

    sqrt_muladd(a, k) = sqrt(muladd(a, a, k))

    @inbounds begin
        for j = 1:n2
            kj1 = ifelse(j <= n2>>1 + 1, j-1, -n2+j-1)
            kj2 = (kj1 * c2)^2

            wavenum = round(Int, sqrt_muladd(c1 * (1 - 1), kj2)) + 1
            if wavenum<=kmax
                out[wavenum] = muladd(abs2(s_fft[1, j]), m1, out[wavenum])
                wc[wavenum] += 1
            end
            for i = 2:n1max-1
                wavenum = round(Int, sqrt_muladd(c1 * (i - 1), kj2)) + 1
                if wavenum<=kmax
                    out[wavenum] = muladd(abs2(s_fft[i, j]), m2, out[wavenum])
                    wc[wavenum] += 2
                end
            end
            wavenum = round(Int, sqrt_muladd(c1 * (n1max - 1), kj2)) + 1
            if wavenum<=kmax
                out[wavenum] = muladd(abs2(s_fft[n1max, j]), d1, out[wavenum])
                wc[wavenum] += d2
            end
        end
    end
    if ptype == 2
        for i = 1:kmax
            @inbounds out[i] /= wc[i]
        end
    end
    out
end

function fft2oneortwosided!(out::Matrix{V}, s_fft::Vector{V}, nfft::Int, onesided::Bool, offset::Int=0) where V <: Complex
    n = length(s_fft)
    copyto!(out, offset+1, s_fft, 1, n)
    if !onesided && n != nfft
        # Convert real FFT to two-sided
        @inbounds for i = 2:n-iseven(nfft)
            out[offset+nfft-i+2] = conj(s_fft[i])
        end
    end
    out
end

# Evaluate a window function at n points, returning both the window
# (or nothing if no window) and the squared L2 norm of the window
compute_window(::Nothing, n::Int) = (nothing, n)
function compute_window(window::Function, n::Int)
    win = window(n)::Vector{Float64}
    norm2 = sum(abs2, win)
    (win, norm2)
end
function compute_window(window::AbstractVector, n::Int)
    length(window) == n || throw(DimensionMismatch("length of window must match input"))
    (window, sum(abs2, window))
end

## PERIODOGRAMS
abstract type TFR{T} end

"""
    Periodogram{T, F<:Union{Frequencies,AbstractRange}, V<:AbstractVector{T}} <: TFR{T}

A Periodogram object with fields:
- `power::V`
- `freq::F`.
See [`power`](@ref) and [`freq`](@ref) for further details.
"""
struct Periodogram{T, F<:Union{Frequencies,AbstractRange}, V <: AbstractVector{T}} <: TFR{T}
    power::V
    freq::F
end

"""
    Periodogram2{T, F1<:Union{Frequencies,AbstractRange}, F2<:Union{Frequencies,AbstractRange}, M<:AbstractMatrix{T}} <: TFR{T}

A Periodogram2 object with fields:
- `power::M`
- `freq1::F1`
- `freq2::F2`
See [`power`](@ref) and [`freq`](@ref) for further details.
"""
struct Periodogram2{T,F1<:Union{Frequencies,AbstractRange},F2<:Union{Frequencies,AbstractRange}, M<:AbstractMatrix{T}} <: TFR{T}
    power::M
    freq1::F1
    freq2::F2
end

"""
    PeriodogramF{T, F<:Union{Frequencies,AbstractRange}, F2<:Union{Frequencies,AbstractRange}, M<:AbstractMatrix{T}} <: TFR{T}

A PeriodogramF object with fields:
- `power::M`
- `freq1::F`
- `Ftest::P`
See [`power`](@ref), [`freq`](@ref), and [`Fpval`](@ref) for further details.
"""
struct PeriodogramF{T,F<:Union{Frequencies,AbstractRange},P<:Vector{Float64},V<:AbstractVector{T}} <: TFR{T}
    power::V
    freq::F
    Fpval::P
end

Fpval(p::PeriodogramF) = p.Fpval

"""
    power(p)

For a [`Periodogram`](@ref), returns the computed power spectral density (PSD) as
a Vector.

For a [`Spectrogram`](@ref), returns the computed power spectral density (PSD) at each frequency and
time bin as a Matrix. Dimensions are frequency × time.

For a [`CrossPowerSpectra`](@ref), returns the pairwise cross power spectral density (CPSD) between each pair
of channels at each frequency. Dimensions are channel x channel x frequency.

# Examples
```jldoctest
julia> power(periodogram([1, 2, 3]; fs=210))
2-element Vector{Float64}:
 0.05714285714285714
 0.009523809523809525
```
"""
power(p::TFR) = p.power

"""
    freq(p)

Returns the frequency bin centers for a given [`Periodogram`](@ref),
[`Spectrogram`](@ref), [`CrossPowerSpectra`](@ref), or [`Coherence`](@ref) object.

Returns a tuple of frequency bin centers for a given `Periodogram2`
object.

# Examples
```jldoctest
julia> freq(periodogram([1, 2, 3]; fs=210))
2-element AbstractFFTs.Frequencies{Float64}:
  0.0
 70.0
```
"""
freq(p::TFR) = p.freq
freq(p::Periodogram2) = (p.freq1, p.freq2)
FFTW.fftshift(p::Periodogram{T,<:Frequencies} where T) =
    Periodogram(p.freq.n_nonnegative == p.freq.n ? p.power : fftshift(p.power), fftshift(p.freq))
FFTW.fftshift(p::Periodogram{T,<:AbstractRange} where T) = p
# 2-d
FFTW.fftshift(p::Periodogram2{T,<:Frequencies,<:Frequencies} where T) =
    Periodogram2(p.freq1.n_nonnegative == p.freq1.n ? fftshift(p.power,2) : fftshift(p.power), fftshift(p.freq1), fftshift(p.freq2))
FFTW.fftshift(p::Periodogram2{T,<:AbstractRange,<:Frequencies} where T) =
    Periodogram2(fftshift(p.power,2), p.freq1, fftshift(p.freq2))
FFTW.fftshift(p::Periodogram2{T,<:AbstractRange,<:AbstractRange} where T) = p

# Compute the periodogram of a signal S, defined as 1/N*X[s(n)]^2, where X is the
# DTFT of the signal S.
"""
    periodogram(s::AbstractVector; onesided=eltype(s)<:Real, nfft=nextfastfft(length(s)), fs=1, window=nothing)

Computes periodogram of a 1-d signal `s` by FFT and returns a
[`Periodogram`](@ref) object.

# Arguments
- `onesided`: For real signals, the two-sided periodogram is symmetric and this
    function returns a one-sided (real only) periodogram by default. A
    two-sided periodogram can be obtained by setting `onesided=false`.
- `nfft`: Specifies the number of points to use for the Fourier
    transform. If `length(s)` < `nfft`, then the input is padded
    with zeros. By default, `nfft` is the closest size for which the
    Fourier transform can be computed with maximal efficiency.
- `fs`: The sample rate of the original signal.
- `window`: An optional window function or vector to be applied to the original
    signal before computing the Fourier transform. The computed
    periodogram is normalized so that the area under the periodogram is
    equal to the uncentered variance (or average power) of the original
    signal.

# Returns
A [`Periodogram`](@ref) object with the 2 computed fields: power, freq.

# Examples
Frequency estimate of `cos(2π(25)t)` with a 1-sided periodogram.
```jldoctest
julia> Fs = 100;                     # Sampling frequency

julia> t = (1:Fs)/Fs;                # 100 time samples

julia> x = cos.(2π*25*t);            # Cosine signal with 25Hz frequency

julia> pxx = periodogram(x; fs=Fs);                 # Periodogram

julia> _, max_index = findmax(pxx.power);           # Find index of max power

julia> pxx.power[max_index], pxx.freq[max_index]    # (power, frequency)
(0.5, 25.0)
```
2-sided periodogram of a rectangle function with Hamming window.
```jldoctest
julia> x = rect(50; padding=50);     # Rectangular pulse function

julia> pxx = periodogram(x; onesided=false, nfft=512, fs=1000, window=hamming);

julia> round(maximum(pxx.power), digits=4)  # Expect max power to be close to 0Hz for a DC signal
0.0182
```
"""
function periodogram(s::AbstractVector{T}; onesided::Bool=T<:Real,
                     nfft::Int=nextfastfft(length(s)), fs::Real=1,
                     window::Union{Function,AbstractVector,Nothing}=nothing) where T<:Number
    onesided && T <: Complex && throw(ArgumentError("cannot compute one-sided FFT of a complex signal"))
    nfft >= length(s) || throw(DomainError((; nfft, n=length(s)), "nfft must be >= n = length(s)"))

    win, norm2 = compute_window(window, length(s))
    if nfft == length(s) && win === nothing && isa(s, StridedArray)
        input = s # no need to pad
    else
        input = zeros(fftintype(T), nfft)
        if win !== nothing
            for i in eachindex(s, win)
                @inbounds input[i] = s[i] * win[i]
            end
        else
            copyto!(input, s)
        end
    end

    s_fft = T <: Real ? rfft(input) : fft(input)
    Periodogram(fft2pow!(zeros(fftabs2type(T), onesided ? (nfft >> 1)+1 : nfft),
                         s_fft, nfft, fs*norm2, onesided),
                onesided ? rfftfreq(nfft, fs) : fftfreq(nfft, fs))
end

# Compute the periodogram of a 2-d signal S. Returns 1/N*X[s(n)]^2, where X is the 2-d
# DTFT of the signal S if radialsum and radialavg are both false (default),
# a radial sum if radialsum=true, or a radial averave if radialavg=true
"""
    periodogram(s::AbstractMatrix; nfft::NTuple{2,Int}=nextfastfft(size(s)), fs=1, radialsum=false, radialavg=false)

Computes periodogram of a 2-d signal using the 2-d FFT and returns a
[`Periodogram2`](@ref) or [`Periodogram`](@ref) object.

# Arguments
- `nfft`: A 2-tuple specifying the number of points to use for the Fourier
    transform for each respective dimension. If `size(s)` < `nfft`, then the input is padded
    with zeros. By default, `nfft` is the closest size for which the
    Fourier transform can be computed with maximal efficiency.
- `fs`: The sample rate of the original signal in both directions.
- `radialsum`: For `radialsum=true`, the value of `power[k]` is proportional to
    ``\\frac{1}{N}\\sum_{k\\leq |k'|<k+1} |X[k']|^2``.
- `radialavg`: For `radialavg=true`, the value of `power[k]` is proportional to
    ``\\frac{1}{N \\#\\{k\\leq |k'|<k+1\\}} \\sum_{k\\leq |k'|<k+1} |X[k']|^2``.
    The computation of `|k'|` takes into account non-square signals
    by scaling the coordinates of the wavevector accordingly.

# Returns
- A [`Periodogram2`](@ref) object by default with the 3 computed fields: power, freq1, freq2.
- A [`Periodogram`](@ref) object is returned for a radially summed or averaged periodogram
    (if `radialsum` or `radialavg` is true, respectively). Only one of `radialsum`
    or `radialavg` can be set to `true` in the function.

# Examples
```jldoctest
julia> x = [1 1; 0 1; 0 0];

julia> pxx = periodogram(x; nfft=(3, 2));   # Returns Periodogram2

julia> power(pxx)
3×2 Matrix{Float64}:
 1.5  0.166667
 0.5  0.166667
 0.5  0.166667

julia> freq(pxx)
([0.0, 0.3333333333333333, -0.3333333333333333], [0.0, -0.5])
```
Radial sum and radial average periodograms
```jldoctest
julia> x = [1 3; 0 1];

julia> periodogram(x; radialsum=true)  # Returns Periodogram
DSP.Periodograms.Periodogram{Float64, AbstractFFTs.Frequencies{Float64}, Vector{Float64}}([6.25, 4.75], [0.0, 0.5])

julia> periodogram(x; radialavg=true)  # Returns Periodogram
DSP.Periodograms.Periodogram{Float64, AbstractFFTs.Frequencies{Float64}, Vector{Float64}}([6.25, 1.5833333333333333], [0.0, 0.5])
```
"""
function periodogram(s::AbstractMatrix{T};
                     nfft::NTuple{2,Int}=nextfastfft(size(s)),
                     fs::Real=1,
                     radialsum::Bool=false, radialavg::Bool=false) where T<:Real
    size(s,1)<=nfft[1] && size(s,2)<=nfft[2] || throw(ArgumentError("nfft must be >= size(s)"))
    size(s,1)>1 && size(s,2)>1 || throw(ArgumentError("dimensions of s must be > 1"))
    if radialsum && radialavg
        throw(ArgumentError("radialsum and radialavg are mutually exclusive"))
    elseif !radialsum && !radialavg
        ptype = 0
    elseif radialsum
        ptype = 1
    else    # if radialavg
        ptype = 2
    end
    norm2 = length(s)
    nmin = minimum(nfft)

    if prod(nfft) == length(s) && isa(s, StridedArray)
        input = s # no need to pad
    else
        input = zeros(fftintype(T), nfft)
        input[1:size(s,1), 1:size(s,2)] = s
    end

    if ptype == 0
        s_fft = fft(input)
        out = Matrix{fftabs2type(T)}(undef, nfft)
        fft2pow2!(out, s_fft, fs * norm2)
        return Periodogram2(out, fftfreq(nfft[1], fs), fftfreq(nfft[2], fs))
    else
        s_fft = rfft(input)
        out = zeros(fftabs2type(T), nmin>>1 + 1)
        fft2pow2radial!(out, s_fft, nfft..., fs * norm2, ptype)
        return Periodogram(out, Frequencies(length(out), length(out), fs / nmin))
    end
end

forward_plan(X::AbstractArray{T}, ::AbstractArray{Complex{T}}) where {T<:Union{Float32, Float64}} =
    plan_rfft(X)
forward_plan(X::AbstractArray{T}, ::AbstractArray{T}) where {T<:Union{ComplexF32, ComplexF64}} =
    plan_fft(X)

struct WelchConfig{F,Fr,W,P,T1,T2,R}
    nsamples::Int
    noverlap::Int
    onesided::Bool
    nfft::Int
    fs::F
    freq::Fr
    window::W
    plan::P
    inbuf::T1
    outbuf::T2
    r::R # inverse normalization
end

"""
    WelchConfig(s::AbstractArray; n=size(s, ndims(s))>>3, noverlap=n>>1,
             onesided=eltype(s)<:Real, nfft=nextfastfft(n),
             fs=1, window)

    WelchConfig(nsamples, eltype; n=nsamples>>3, noverlap=n>>1,
             onesided=eltype<:Real, nfft=nextfastfft(n),
             fs=1, window)

Captures all configuration options for [`welch_pgram`](@ref) in a single struct (akin to
[`MTConfig`](@ref)). When passed on the second argument of [`welch_pgram`](@ref), computes the
periodogram based on segments with `n` samples with overlap of `noverlap` samples, and
returns a Periodogram object. For a Bartlett periodogram, set `noverlap=0`. See
[`periodogram`](@ref) for description of optional keyword arguments.

!!! note

    WelchConfig precomputes an fft plan, and preallocates the necessary intermediate buffers.
    Thus, repeated calls to `welch_pgram` that use the same `WelchConfig` object
    will be more efficient than otherwise possible.

!!! warning "Concurrent use"

    `WelchConfig` owns mutable FFT input and output buffers. Reuse a configuration
    sequentially, but do not share it between concurrent `welch_pgram` or
    `welch_pgram!` calls. Give each concurrent task its own configuration (and its
    own output array when using `welch_pgram!`).

# Examples
```jldoctest
julia> x = 1:8;

julia> wconfig1 = WelchConfig(x; n=length(x), noverlap=0, window=hanning, nfft=16);

julia> wconfig2 = WelchConfig(8, Float64; n=length(x), noverlap=0, window=hanning, nfft=16);
```

Create separate configurations before starting concurrent tasks:

```jldoctest
julia> signals = [sinpi.((0:63) ./ 8), cospi.((0:63) ./ 8)];

julia> configs = [WelchConfig(signal; window=hanning) for signal in signals];

julia> tasks = map(signals, configs) do signal, config
           Threads.@spawn welch_pgram(signal, config)
       end;

julia> spectra = fetch.(tasks);

julia> all(power(spectra[i]) == power(welch_pgram(signals[i]; window=hanning)) for i in eachindex(signals))
true
```
"""
function WelchConfig(nsamples::Integer, ::Type{T};
    n::Int=Int(nsamples >> 3), noverlap::Int=Int(n >> 1),
    onesided::Bool=T <: Real, nfft::Int=nextfastfft(n),
    fs::Real=1, window::Union{Function,AbstractVector,Nothing}=welch_config_default_window()
) where T

    onesided && T <: Complex && throw(ArgumentError("cannot compute one-sided FFT of a complex signal"))
    nfft >= n || throw(DomainError((; nfft, n), "nfft must be >= n"))

    win, norm2 = compute_window(window, n)
    r = fs * norm2
    inbuf = zeros(float(T), nfft)
    outbuf = Vector{fftouttype(T)}(undef, T<:Real ? (nfft >> 1)+1 : nfft)
    plan = forward_plan(inbuf, outbuf)

    freq = onesided ? rfftfreq(nfft, fs) : fftfreq(nfft, fs)

    return WelchConfig(n, noverlap, onesided, nfft, fs, freq, win, plan, inbuf, outbuf, r)
end

function WelchConfig(data::AbstractArray; kwargs...)
    return WelchConfig(size(data, ndims(data)), eltype(data); kwargs...)
end

function welch_config_default_window()
    # deprecation added in 0.8, TODO for 0.9: replace with just `hanning`
    Base.depwarn("Omitting `window` is deprecated; \
        specify `window=nothing` for the old behaviour or `window=hanning` for the future default.", :WelchConfig)
    return nothing
end

# Compute an estimate of the power spectral density of a signal s via Welch's
# method.  The resulting periodogram has length N and is computed with an overlap
# region of length M.  The method is detailed in "The Use of Fast Fourier Transform
# for the Estimation of Power Spectra: A Method based on Time Averaging over Short,
# Modified Periodograms."  P. Welch, IEEE Transactions on Audio and Electroacoustics,
# vol AU-15, pp 70-73, 1967.
"""
    welch_pgram(s::AbstractVector, n=div(length(s), 8), noverlap=div(n, 2); onesided=eltype(s)<:Real,
                nfft=nextfastfft(n), fs=1, window)

Computes the Welch periodogram of a signal `s` based on segments with `n` samples
with overlap of `noverlap` samples, and returns a [`Periodogram`](@ref) object.

`welch_pgram` by default divides `s` into 8 segments with 50% overlap between them.
For a Bartlett periodogram, set `noverlap=0`.

See [`periodogram`](@ref) for description of optional keyword arguments.

# Examples
```jldoctest
julia> x = rect(10; padding=20);

julia> power(welch_pgram(x; window=nothing))                    # 1-sided periodogram
2-element Vector{Float64}:
 0.9523809523809523
 0.04761904761904761

julia> power(welch_pgram(x; onesided=false, window=nothing))    # 2-sided periodogram
3-element Vector{Float64}:
 0.9523809523809523
 0.023809523809523805
 0.023809523809523805


julia> power(welch_pgram(x, 5; onesided=false, window=hanning)) # 5 samples segment
5-element Vector{Float64}:
 0.8888888888888888
 0.3807834425694269
 0.008105446319461968
 0.008105446319461968
 0.3807834425694269

```
welch_pgram with ``x = sin(2π(100)t) + 2sin(2π(150)t) + noise ``
```jldoctest
julia> Fs = 1000;                         # Sampling frequency

julia> t = (1:Fs)/Fs;                     # 1000 time samples

julia> f = [100 150];                     # 100Hz & 150Hz frequencies

julia> A = [1; 2];                        # Amplitudes

julia> x = sin.(2π*f.*t)*A + randn(1000); # Noise corrupted x signal

julia> pxx = welch_pgram(x, 100; fs=Fs, nfft=512, window=hamming);
```
"""
function welch_pgram(s::AbstractVector, n::Int=length(s)>>3, noverlap::Int=n>>1; kwargs...)
    welch_pgram(s, WelchConfig(s; n, noverlap, kwargs...))
end

"""
    welch_pgram!(out::AbstractVector, s::AbstractVector, n=div(length(s), 8),
                 noverlap=div(n, 2); onesided=eltype(s)<:Real, nfft=nextfastfft(n),
                 fs=1, window=nothing)

Computes the Welch periodogram of a signal `s`, based on segments with `n` samples with
overlap of `noverlap` samples, and returns a [`Periodogram`](@ref) object. The Power Spectral Density
(PSD) of Welch periodogram is stored in `out`.

`welch_pgram!` by default divides `s` into 8 segments with 50% overlap between them.
For a Bartlett periodogram, set `noverlap=0`.

See [`periodogram`](@ref) for description of optional keyword arguments.

# Examples
```jldoctest
julia> Fs = 100;                     # Sampling frequency

julia> t = (1:Fs)/Fs;                # 100 time samples

julia> x = cos.(2π*25*t);            # Cosine signal with 25Hz frequency

julia> nfft = 512;

julia> y = vec(zeros(1, nfft));

julia> pxx = welch_pgram!(y, x, 10; onesided=false, nfft=nfft, fs=Fs);

julia> y == power(pxx)
true
```
"""
function welch_pgram!(output::AbstractVector, s::AbstractVector, n::Int=length(s)>>3, noverlap::Int=n>>1;
                      kwargs...)
    welch_pgram!(output, s, WelchConfig(s; n, noverlap, kwargs...))
end

"""
    welch_pgram(s::AbstractVector, config::WelchConfig)

Computes the Welch periodogram of the given signal `s` using a predefined [`WelchConfig`](@ref) object.
The configuration can be reused sequentially; use a separate configuration for each concurrent task.
See the ownership warning in [`WelchConfig`](@ref).

# Examples
```jldoctest
julia> x = rect(10; padding=20);

julia> wconfig = WelchConfig(x; fs=1000, window=hamming);

julia> welch_pgram(x, wconfig);
```
"""
function welch_pgram(s::AbstractVector{T}, config::WelchConfig) where T<:Number
    out = Vector{fftabs2type(T)}(undef, config.onesided ? (config.nfft >> 1)+1 : config.nfft)
    return welch_pgram_helper!(out, s, config)
end

"""
    welch_pgram!(out::AbstractVector, s::AbstractVector, config::WelchConfig)

Computes the Welch periodogram of the given signal `s`, using a predefined
[`WelchConfig`](@ref) object. The Power Spectral Density (PSD) of Welch
periodogram is stored in `out`.

# Examples
```jldoctest
julia> Fs = 100;                     # Sampling frequency

julia> t = (1:Fs)/Fs;                # 100 time samples

julia> x = cos.(2π*25*t);            # Cosine signal with 25Hz frequency

julia> nfft = 512;

julia> y = vec(zeros(1, nfft));

julia> wconfig = WelchConfig(x; n=10, onesided=false, nfft=nfft, fs=Fs, window=hamming);

julia> pxx = welch_pgram!(y, x, wconfig);

julia> y == power(pxx)
true
```
"""
function welch_pgram!(out::AbstractVector, s::AbstractVector{T}, config::WelchConfig) where {T<:Number}
    if length(out) != length(config.freq)
        throw(DimensionMismatch(lazy"""Expected `output` to be of length `length(config.freq)`;
            got `length(output)` = $(length(out)) and `length(config.freq)` = $(length(config.freq))"""))
    elseif eltype(out) != fftabs2type(T)
        throw(ArgumentError(lazy"Eltype of output ($(eltype(out))) doesn't match the expected type: $(fftabs2type(T))."))
    elseif float(T) != eltype(config.inbuf)
        throw(ArgumentError(lazy"float(eltype(s)) = $T doesn't match the eltype of the input buffer: $(eltype(config.inbuf))."))
    end
    welch_pgram_helper!(out, s, config)
end

function welch_pgram_helper!(out::AbstractVector, s::AbstractVector, config::WelchConfig)
    fill!(out, 0)
    sig_split = arraysplit(s, config.nsamples, config.noverlap, config.nfft, config.window;
                           buffer=config.inbuf)

    r = length(sig_split) * config.r

    for sig in sig_split
        mul!(config.outbuf, config.plan, sig)
        fft2pow!(out, config.outbuf, config.nfft, r, config.onesided)
    end

    Periodogram(out, config.freq)
end

## SPECTROGRAM

const Float64Range = typeof(range(0.0, step=1.0, length=2))
"""
    Spectrogram{T, F<:Union{Frequencies,AbstractRange}, M<:AbstractMatrix{T}} <: TFR{T}

A Spectrogram object with fields:
- `power::M`
- `freq::F`
- `time::Float64Range`
See [`power`](@ref), [`freq`](@ref) and [`time`](@ref) for further details.
"""
struct Spectrogram{T,F<:Union{Frequencies,AbstractRange}, M<:AbstractMatrix{T}} <: TFR{T}
    power::M
    freq::F
    time::Float64Range
end
FFTW.fftshift(p::Spectrogram{T,<:Frequencies} where T) =
    Spectrogram(p.freq.n_nonnegative == p.freq.n ? p.power : fftshift(p.power, 1), fftshift(p.freq), p.time)
FFTW.fftshift(p::Spectrogram{T,<:AbstractRange} where T) = p

"""
    time(p)

Returns the time bin centers for a given [`Spectrogram`](@ref) object.

# Examples
```jldoctest
julia> time(spectrogram(0:1/20:1; fs=8000))
0.000125:0.000125:0.0025
```
"""
Base.time(p::Spectrogram) = p.time

"""
    spectrogram(s, n=div(length(s), 8), noverlap=div(n, 2); onesided=eltype(s)<:Real, nfft=nextfastfft(n), fs=1, window=nothing)

Computes the spectrogram of a signal `s` based on segments with `n` samples
with overlap of `noverlap` samples, and returns a [`Spectrogram`](@ref) object.

`spectrogram` by default divides `s` into 8 segments with 50% overlap between them.
See [`periodogram`](@ref) for description of optional keyword arguments.

The returned [`Spectrogram`](@ref) object stores the 3 computed fields: power, freq and time. See [`power`](@ref),
[`freq`](@ref) and [`time`](@ref) for further details.

# Examples
```jldoctest
julia> Fs = 1000;

julia> t = 0:1/Fs:1-1/Fs;

julia> x = sin.(2π*100*t.*t);

julia> spec = spectrogram(x; fs=Fs);

julia> size(power(spec))
(63, 14)

julia> size(freq(spec))
(63,)

julia> time(spec)
0.0625:0.063:0.8815
```

"""
function spectrogram(s::AbstractVector{T}, n::Int=length(s)>>3, noverlap::Int=n>>1;
                     onesided::Bool=T<:Real,
                     nfft::Int=nextfastfft(n), fs::Real=1,
                     window::Union{Function,AbstractVector,Nothing}=nothing) where T

    out = stft(s, n, noverlap, PSDOnly(); onesided, nfft, fs, window)
    Spectrogram(out, onesided ? rfftfreq(nfft, fs) : fftfreq(nfft, fs),
                (n/2 : n-noverlap : (size(out,2)-1)*(n-noverlap)+n/2) / fs)

end

struct PSDOnly end
stfttype(T::Type, ::PSDOnly) = fftabs2type(T)
stfttype(T::Type, ::Nothing) = fftouttype(T)

"""
    stft(s, n=div(length(s), 8), noverlap=div(n, 2); onesided=eltype(s)<:Real, nfft=nextfastfft(n), fs=1, window=nothing)

Computes the Short Time Fourier Transform (STFT) of a signal `s` based on segments with
`n` samples with overlap of `noverlap` samples, and returns a matrix containing the STFT
coefficients.

`stft` by default divides `s` into 8 segments with 50% overlap between them. See [`periodogram`](@ref)
for description of optional keyword arguments.

The STFT computes the DFT over `K` sliding windows (segments) of the signal `s`. This returns a `J` x `K` matrix where
`J` is the number of DFT coefficients and `K` the number of windowed segments. The `k`th column of the returned matrix
contains the DFT coefficients for the `k`th segment.

# Examples
```jldoctest
julia> Fs = 1000;

julia> t = 0:1/Fs:5-1/Fs;

julia> x = sin.(2π*t.*t);

julia> size(stft(x; window=hamming))
(313, 14)

julia> size(stft(x, 500, 250; onesided=false, window=hanning))
(500, 19)
```
"""
function stft(s::AbstractVector{T}, n::Int=length(s)>>3, noverlap::Int=n>>1,
              psdonly::Union{Nothing,PSDOnly}=nothing;
              onesided::Bool=T<:Real, nfft::Int=nextfastfft(n), fs::Real=1,
              window::Union{Function,AbstractVector,Nothing}=nothing) where T
    onesided && T <: Complex && throw(ArgumentError("cannot compute one-sided FFT of a complex signal"))

    win, norm2 = compute_window(window, n)
    sig_split = arraysplit(s, n, noverlap, nfft, win)
    nout = onesided ? (nfft >> 1)+1 : nfft
    out = zeros(stfttype(T, psdonly), (nout, length(sig_split)))
    tmp = Vector{fftouttype(T)}(undef, T<:Real ? (nfft >> 1)+1 : nfft)
    r = fs*norm2

    plan = forward_plan(sig_split.buf, tmp)
    offset = 0
    for sig in sig_split
        mul!(tmp, plan, sig)
        if isa(psdonly, PSDOnly)
            fft2pow!(out, tmp, nfft, r, onesided, offset)
        else
            fft2oneortwosided!(out, tmp, nfft, onesided, offset)
        end
        offset += nout
    end
    out
end

include("multitaper.jl")

end # end module definition
