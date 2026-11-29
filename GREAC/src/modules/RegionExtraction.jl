module RegionExtraction

using ..DataIO,
    ..KmerExtraction,
    AbstractFFTs,
    DSP,
    Statistics,
    Normalization,
    FASTX,
    FLoops

export RegionExtraction

# Máscaras por classe, na ordem do readdir, unidas por OR em intervalos (início, fim)
function regionsConjuction(masks::Vector{BitVector})::Vector{Tuple{Int,Int}}

    # ponytail: trunca no tamanho da 1ª classe. É o que o código anterior fazia na
    # prática: escrevia fora do BitArray (sob @inbounds) quando uma classe posterior
    # era mais longa, e esses bits ficavam fora da máscara. O OR com padding até a
    # maior classe muda as regiões; corrigir à parte, medindo o impacto.
    hit_region = copy(masks[1])
    for marked in masks[2:end]
        n = min(length(hit_region), length(marked))
        hit_region[1:n] .|= view(marked, 1:n)
    end

    extracted_regions = Vector{Tuple{Int,Int}}()

    init_pos = 1
    current::Bool = false

    for i in eachindex(hit_region)
        if (hit_region[i] && !current)
            current = true
            init_pos = i
        elseif (!hit_region[i] && current)
            push!(extracted_regions, (init_pos, i - 1))
            init_pos = i
            current = false
        end
    end

    if (current)
        push!(extracted_regions, (init_pos, length(hit_region)))
    end

    function count_region_length(regions)::Int
        total_length = 0
        for (i, e) in regions
            total_length += e - i
        end
        return total_length
    end

    @info count_region_length(extracted_regions)
    return extracted_regions

end

# Histograma de presença dos k-mers por janela, por classe. A janela é
# window × menor sequência da classe. Não depende do threshold: o sweep reusa.
function class_histograms(
    kmerset::Set{String},
    classes::Vector{String},
    class_sequences::Dict{String,Vector{String}},
    wnwPercent::Float32)

    @info "Threads:" Threads.nthreads()
    kmer_vector::Vector{String} = collect(kmerset)

    return map(classes) do variant
        println("Processing $variant")
        sequences::Vector{String} = class_sequences[variant]
        minSeqLength::UInt64 = minimum(map(length, sequences))
        wnwSize::UInt64 = ceil(UInt64, minSeqLength * wnwPercent)
        @info "Window size = $(Int(wnwSize))"
        (hist=window_histogram(kmer_vector, wnwSize, sequences),
            wsize=wnwSize, maxlen=maximum(length, sequences), n=length(sequences))
    end
end

class_masks(hists, histogramThreshold::Float16)::Vector{BitVector} =
    [threshold_mask(h.hist, h.n, h.wsize, h.maxlen, histogramThreshold) for h in hists]

function window_histogram(
    exclusiveKmers::Vector{String},
    wndwSize::UInt64,
    sequences::Vector{String}
)::Vector{UInt32}

    @assert all(≤(wndwSize), length.(exclusiveKmers)) "All k-mers must be ≤ window size"

    k_len::Int = length(exclusiveKmers[1])
    maxSeqLen = maximum(length, sequences)
    total_windows = maxSeqLen - wndwSize + 1

    kmer_index = KmerExtraction.KmerIndex(exclusiveKmers)

    @floop for seq in sequences
        # Array de diferenças: +1 no início e -1 após o fim de cada intervalo de janelas,
        # a soma acumulada > 0 indica janela coberta (O(L) em vez de O(L·W))
        coverage_diff = zeros(Int32, total_windows + 1)

        KmerExtraction.foreach_kmer(codeunits(seq), k_len) do pos, code
            if KmerExtraction.kmer_position(kmer_index, code) > 0
                start_window = max(1, pos - Int(wndwSize) + k_len)
                end_window = min(total_windows, pos)

                if start_window <= end_window
                    @inbounds coverage_diff[start_window] += 1
                    @inbounds coverage_diff[end_window+1] -= 1
                end
            end
        end

        window_coverage = UInt32.(view(cumsum(coverage_diff), 1:total_windows) .> 0)

        @reduce(histogram = zeros(UInt32, total_windows) .+ window_coverage)
    end

    return histogram
end

# Marca as janelas presentes em ≥ threshold das sequências da classe
function threshold_mask(
    histogram::Vector{UInt32},
    n_seqs::Int,
    wndwSize::UInt64,
    maxSeqLen::Int,
    histogramThreshold::Float16
)::BitVector

    threshold_count = ceil(n_seqs * Float64(histogramThreshold))
    # threshold_mincount = UInt64(ceil(length(sequences) * 0.15))

    h_len = length(histogram)
    # hist = lowpass_filter(histogram_u16)
    # As janelas i-2..i+2 de cada pico formam um único intervalo contíguo,
    # marcado com array de diferenças
    marked_diff = zeros(Int, maxSeqLen + 1)
    @inbounds for i in eachindex(histogram)
        if (histogram[i] >= threshold_count)
            init = max(1, i - 2)
            end_pos = min(maxSeqLen, min(h_len, i + 2) + Int(wndwSize) - 1)
            marked_diff[init] += 1
            marked_diff[end_pos+1] -= 1
        end
    end
    marked = BitVector(view(cumsum(marked_diff), 1:maxSeqLen) .> 0)
    return marked
end

function lowpass_filter(hist)
    freq = rfftfreq(length(hist))

    var_fft = rfft(hist)
    # Generate frequency bins for real FFT
    # For rfft, we only need frequencies up to Nyquist frequency
    freq = rfftfreq(length(hist))
    @inbounds for i in eachindex(freq)
        if freq[i] >= 0.01
            var_fft[i] = 0
        end
    end
    return irfft(var_fft, length(hist))
end

function getOccursin(
    sequence::String,
    kmerset::Vector{String})::Vector{Int}

    occurrences_pos = Set{Int}()
    @inbounds for i in eachindex(kmerset)
        regex = Regex("\\Q$(kmerset[i])\\E")
        match_positions = [m.offset for m in eachmatch(regex, sequence, overlap=true)]
        union!(occurrences_pos, Set(match_positions))
    end
    return collect(occurrences_pos)
end

function occursinKmer(
    kmer::String,
    windowBuffer::Union{SubArray,Vector{UInt8}}
)::Bool
    return occursin(Regex("\\Q$kmer\\E"), String(windowBuffer))
end

#=
Codeunits "regex", beacuse is a byte comparison 
=#
function occursinKmerBit(
    kmer::Base.CodeUnits,
    windowBuffer::Union{SubArray,Vector{UInt8}}
)::Bool
    wlen = length(windowBuffer)
    klen = length(kmer)

    @inbounds for i in 1:(wlen-klen+1)
        match = true
        for j in 1:klen
            (windowBuffer[i+j-1] ≠ kmer[j]) && (match=false; break)
        end
        match && return true
    end
    return false

end

end


