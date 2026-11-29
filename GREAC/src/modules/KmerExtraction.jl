module KmerExtraction

using ..DataIO, DataFrames, Parquet2

export KmerExtraction

function rolling_hash_kmers(
    sequence::String,
    kmer_hash_map::Dict{UInt64,Tuple{String,Int32}},
    k_len::Int)::Dict{UInt64,Tuple{String,Int32}}

    seq_len = length(sequence)

    update_hashmap = Dict{UInt64,Tuple{String,Int32}}()

    if seq_len < k_len
        error("K-mer size must be greater than the inputed sequence")
    end
    if length(keys(kmer_hash_map)) == 0
        error("0 k-mers found!")
    end

    base = UInt64(64)

    power = UInt64(1)
    for i in 1:(k_len-1)
        power *= base
    end

    # Have to init the hash
    current_hash = UInt64(0)
    @inbounds for i in 1:k_len
        current_hash = current_hash * base + UInt64(sequence[i])
    end

    if haskey(kmer_hash_map, current_hash)
        update_hashmap[current_hash] = kmer_hash_map[current_hash]
        kmer, value = update_hashmap[current_hash]
        update_hashmap[current_hash] = (kmer, value + 1)
    end

    @inbounds for i in (k_len+1):seq_len
        current_hash = current_hash - UInt64(sequence[i-k_len]) * power
        current_hash = current_hash * base + UInt64(sequence[i])


        if haskey(kmer_hash_map, current_hash)
            if haskey(update_hashmap, current_hash)
                kmer, value = update_hashmap[current_hash]
                update_hashmap[current_hash] = (kmer, value + 1)
            else
                update_hashmap[current_hash] = kmer_hash_map[current_hash]
                kmer, value = update_hashmap[current_hash]
                update_hashmap[current_hash] = (kmer, value + 1)
            end
        end
    end

    return update_hashmap

end

# 2 bits encoding (A=0, C=1, G=2, T=3):  k-mer = UInt64 exato, without colision for k ≤ 32. 
# Other bytes are equal 0xff so only kmers containing ACGT are consider
const NT2BITS = let t = fill(0xff, 256)
    for (c, v) in zip("ACGT", 0:3)
        t[Int(c)+1] = UInt8(v)
    end
    t
end
const ACGT_BYTES = codeunits("ACGT")

const MAX_K = 32

# Endereçamento direto (BitVector de 4^k bits) até este k: 4^13 bits = 8 MB
const DIRECT_MAX_K = 13

function encode_kmer(kmer::AbstractString)::UInt64
    code = UInt64(0)
    for b in codeunits(kmer)
        v = @inbounds NT2BITS[Int(b)+1]
        v == 0xff && error("k-mer com base fora de ACGT: $kmer")
        code = (code << 2) | v
    end
    return code
end

decode_kmer(code::UInt64, k::Int)::String = String([ACGT_BYTES[Int((code>>(2*(k-j)))&0x3)+1] for j in 1:k])

# Chama f(pos, code) para cada k-mer válido da sequência; pos é o início (1-based)
@inline function foreach_kmer(f::F, seq::AbstractVector{UInt8}, k::Int) where {F}
    mask = (UInt64(1) << (2 * k)) - UInt64(1) # k = 32: 1 << 64 == 0, a máscara vira typemax
    code = UInt64(0)
    valid = 0 # bases ACGT consecutivas até i
    @inbounds for i in 1:length(seq)
        v = NT2BITS[Int(seq[i])+1]
        if v == 0xff
            valid = 0
        else
            code = ((code << 2) | v) & mask
            valid += 1
            valid >= k && f(i - k + 1, code)
        end
    end
    return nothing
end

# Consulta de um conjunto de k-mers: BitVector de 4^k para descartar rápido os
# ausentes (k ≤ DIRECT_MAX_K) e Dict para a posição de cada k-mer no vetor de entrada
struct KmerIndex
    k::Int
    present::BitVector # vazio quando k > DIRECT_MAX_K
    position::Dict{UInt64,Int32}
end

function KmerIndex(kmers::AbstractVector{String})
    k = length(first(kmers))
    position = Dict{UInt64,Int32}()
    sizehint!(position, length(kmers))
    for (j, kmer) in enumerate(kmers)
        length(kmer) == k || error("Todos os k-mers devem ter o mesmo tamanho")
        position[encode_kmer(kmer)] = Int32(j)
    end
    present = falses(k <= DIRECT_MAX_K ? 4^k : 0)
    if k <= DIRECT_MAX_K
        for code in keys(position)
            present[code+1] = true
        end
    end
    return KmerIndex(k, present, position)
end

# Posição do k-mer no índice, 0 se não pertence
@inline function kmer_position(ix::KmerIndex, code::UInt64)::Int32
    if ix.k <= DIRECT_MAX_K
        @inbounds ix.present[code+1] || return Int32(0)
    end
    return get(ix.position, code, Int32(0))
end

# k-mers distintos de uma sequência (códigos ordenados) e o número de ocorrências de cada
const KmerCounts = Tuple{Vector{UInt64},Vector{Int32}}

function sorted_kmer_counts(seq::AbstractVector{UInt8}, k::Int)::KmerCounts
    length(seq) < k && error("K-mer size must be greater than the inputed sequence")

    codes = UInt64[]
    sizehint!(codes, length(seq))
    foreach_kmer((_, code) -> push!(codes, code), seq, k)
    sort!(codes)

    # compacta os repetidos no próprio vetor, contando as ocorrências
    counts = Int32[]
    n = 0
    @inbounds for i in eachindex(codes)
        if n > 0 && codes[n] == codes[i]
            counts[n] += Int32(1)
        else
            n += 1
            codes[n] = codes[i]
            push!(counts, Int32(1))
        end
    end
    resize!(codes, n)
    return codes, counts
end

# Interseção de dois conjuntos ordenados (merge linear), somando as ocorrências
function intersect_sum(a::KmerCounts, b::KmerCounts)::KmerCounts
    (ka, ca), (kb, cb) = a, b
    codes, counts = UInt64[], Int32[]
    sizehint!(codes, min(length(ka), length(kb)))
    i, j = 1, 1
    @inbounds while i <= length(ka) && j <= length(kb)
        if ka[i] < kb[j]
            i += 1
        elseif ka[i] > kb[j]
            j += 1
        else
            push!(codes, ka[i])
            push!(counts, ca[i] + cb[j])
            i += 1
            j += 1
        end
    end
    return codes, counts
end

# k-mers presentes em todas as sequências, com as ocorrências somadas. Divide as
# sequências ao meio, processa as metades em paralelo e intersecta. Abaixo de
# `cutoff` faz o fold sequencial, o que limita a memória a ~2 conjuntos por folha
function conserved_kmers(sequences::AbstractVector{String}, k::Int, cutoff::Int)::KmerCounts
    n = length(sequences)
    if n <= cutoff
        acc = sorted_kmer_counts(codeunits(sequences[1]), k)
        for seq in view(sequences, 2:n)
            isempty(acc[1]) && break
            acc = intersect_sum(acc, sorted_kmer_counts(codeunits(seq), k))
        end
        return acc
    end
    mid = n ÷ 2
    left = Threads.@spawn conserved_kmers(view(sequences, 1:mid), k, cutoff)
    right = conserved_kmers(view(sequences, (mid+1):n), k, cutoff)
    return intersect_sum(fetch(left), right)
end

# Corte de máxima entropia: ordena as contagens e escolhe o ponto s que maximiza
# H(A) + H(B), com A = p[1:s] e B = p[s+1:end] renormalizados. Como
# H(p[a:b]/P) = log P - Σ p log p / P, as somas de prefixo (A) e de sufixo (B)
# dão cada ponto em O(1): O(m log m) no total, pela ordenação, em vez de O(m²)
function max_entropy(counts::AbstractVector{<:Integer})
    data = sort(counts, rev=true)
    p = data ./ sum(data)
    m = length(p)

    plogp = [x > 0.0 ? x * log(x) : 0.0 for x in p]
    P_a, S_a = cumsum(p), cumsum(plogp)
    # sufixo somado de trás para frente: evita o cancelamento de 1 - P_a
    P_b, S_b = reverse(cumsum(reverse(p))), reverse(cumsum(reverse(plogp)))

    h(P, S) = P > 0.0 ? log(P) - S / P : 0.0
    # Cut the cruve in the first peak
    max_value = 0.0
    max_value_idx = 0
    #entropy_curve = [h(P_a[s], S_a[s]) + h(P_b[s+1], S_b[s+1]) for s in 1:(m-1)]
    for s in 1:(m-1)
        point_value = h(P_a[s], S_a[s]) + h(P_b[s+1], S_b[s+1])
        if point_value < max_value
            break
        end
        max_value = point_value
        max_value_idx = s
    end

    # Encontrar índice de máxima entropia
    # frequency = data[argmax(entropy_curve)]
    frequency = data[max_value_idx]
    @show frequency

    return frequency
end

max_entropy(kmers::Dict{String,Int32}) = max_entropy(collect(values(kmers)))

# Etapa 1. Para cada classe, os k-mers presentes em todas as suas sequências
# (count = ocorrências somadas) e os que passam o corte de entropia (selected).
# exclusive marca o conjunto final: a união dos conservados menos os
# selecionados em mais de uma classe. Uma linha por (classe, k-mer).
function get_exclusive_kmers(
    k_len::Int,
    classes::Vector{String},
    class_sequences::Dict{String,Vector{String}})::Tuple{DataFrame,Dict{String,String}}

    1 <= k_len <= MAX_K || error("k = $k_len não suportado: a codificação de 2 bits em UInt64 comporta k ≤ $MAX_K")

    meta = Dict{String,String}("k" => string(k_len), "classes" => join(classes, ","))
    per_class = Vector{Tuple{String,Vector{UInt64},Vector{Int32},BitVector}}()

    for variant in classes
        println("Getting $variant k-mers")

        sequences::Vector{String} = class_sequences[variant]
        isempty(sequences) && error("No sequences found for $variant")
        # ponytail: ~2 folhas por thread; se a memória apertar com genomas grandes, aumente o cutoff
        cutoff = max(1, cld(length(sequences), 2 * Threads.nthreads()))
        @info "Cutoff = $cutoff"
        codes, counts = conserved_kmers(sequences, k_len, cutoff)

        if length(codes) <= 1
            error("Insufficient k-mers found!")
        else
            @info "Found $(length(codes)) kmers for $variant"
        end

        freq = max_entropy(counts)
        selected = counts .>= freq
        push!(per_class, (variant, codes, counts, selected))
        meta["n_seqs:$variant"] = string(length(sequences))
        meta["entropy_cutoff:$variant"] = string(freq)

        @info "Selected $(count(selected)) kmers for $variant"
    end

    # Selecionados em ≥ 2 classes: cada classe contribui com códigos únicos, então
    # um código repetido no vetor ordenado das seleções aparece em mais de uma classe
    all_selected = sort!(reduce(vcat, [codes[selected] for (_, codes, _, selected) in per_class]))
    shared = Set{UInt64}(all_selected[i] for i in 2:length(all_selected) if all_selected[i] == all_selected[i-1])

    col_class, col_kmer, col_count, col_selected, col_exclusive = String[], String[], Int32[], Bool[], Bool[]
    for (variant, codes, counts, selected) in per_class
        append!(col_class, fill(variant, length(codes)))
        append!(col_kmer, decode_kmer.(codes, k_len))
        append!(col_count, counts)
        append!(col_selected, selected)
        append!(col_exclusive, [!(c in shared) for c in codes])
    end

    table = DataFrame(class=col_class, kmer=col_kmer, count=col_count, selected=col_selected,
        exclusive=col_exclusive)
    sort!(table, [:class, :kmer])
    return table, meta
end

function compute_hash(s::String)::UInt64
    h = UInt64(0)
    # base = UInt64(4^length(s))
    base = UInt64(64)

    for char in s
        h = h * base + UInt64(char)
    end

    return h
end

# Tabela em Parquet (zstd), com os metadados (k, treino, corte por classe) no
# próprio arquivo: pd.read_parquet(p) lê a tabela, pyarrow.parquet.read_schema(p).metadata os metadados
function save_kmers(path::String, table::DataFrame, meta::Dict{String,String})::String
    return DataIO.atomic_write(path) do tmp
        Parquet2.writefile(tmp, table; compression_codec=:zstd, metadata=meta)
    end
end

function load_kmers(path::String)::Tuple{DataFrame,Dict{String,String}}
    ds = Parquet2.Dataset(path)
    return DataFrame(ds; copycols=true), Dict{String,String}(Parquet2.metadata(ds))
end

# Conjunto final que as etapas seguintes usam
kmerset(table::DataFrame)::Set{String} = Set{String}(table.kmer[table.exclusive])

end
