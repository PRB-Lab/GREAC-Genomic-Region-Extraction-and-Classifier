module GREAC

include("modules/DataIO.jl")
include("modules/KmerExtraction.jl")
include("modules/RegionExtraction.jl")
include("modules/ClassificationModel.jl")
include("modules/Report.jl")

using FLoops,
    FASTX,
    LinearAlgebra,
    Normalization,
    Statistics,
    ArgParse,
    .DataIO,
    .KmerExtraction,
    .RegionExtraction,
    .ClassificationModel,
    .Report,
    CSV,
    DataFrames,
    Dates

export GREAC


################# FASE 1 - KMERS EXTRACTION ##########################
function kmerTable(classes, seqs, trainDir, fp, groupName, k)
    table, meta = KmerExtraction.get_exclusive_kmers(k, classes, seqs)
    merge!(meta, Dict("group" => groupName, "train_dir" => abspath(trainDir),
        "train_fingerprint" => fp, "created" => string(now())))
    return table, meta
end

# Training Kmers
function kmersFor(classes, seqs, trainDir, fp, groupName, k; reuse::Bool, save::Bool)
    path = kmersFile(storeDir(groupName, "kmers"), groupName, k, fp)
    if reuse && isfile(path)
        @info "Reusing k-mers from $path"
        return first(KmerExtraction.load_kmers(path)), path
    end
    table, meta = kmerTable(classes, seqs, trainDir, fp, groupName, k)
    save || return table, ""
    KmerExtraction.save_kmers(path, table, meta)
    @info "K-mers saved at $path"
    return table, path
end


function handle_extract_kmers(args, groupName::String, no_cache::Bool)
    trainDir::String = args["train-dir"]
    k::Int = args["k-len"]
    fp = DataIO.fingerprint(trainDir)
    path = kmersFile(something(args["output-directory"], storeDir(groupName, "kmers")), groupName, k, fp)

    if !no_cache && isfile(path)
        @info "K-mers already extracted for this train-dir: $path"
    else
        classes, seqs = DataIO.load_classes(trainDir)
        KmerExtraction.save_kmers(path, kmerTable(classes, seqs, trainDir, fp, groupName, k)...)
        @info "K-mers saved at $path"
    end
    println(path)
end

###########################################
################# FASE 2 - REGIONS EXTRACTION ##########################
function handle_train(args, groupName::String, window::Float32, no_cache::Bool)
    @info "Starting model training" args window groupName
    _, path = trainModel(
        args["train-dir"],
        groupName,
        args["k-len"],
        window,
        args["threshold"],
        args["classifier"];
        kmers_file=args["kmers"],
        reuse=(!no_cache),
        model_dir=something(args["output-directory"], storeDir(groupName, "models"))
    )
    println(path)
end

function fitModel(kmerset::Set{String}, classes, seqs, masks, use_xg::Bool)
    meta_data = Dict{String,Int}()
    byte_seqs = Dict{String,Vector{Base.CodeUnits}}()

    for variant in classes
        byte_seqs[variant] = Base.CodeUnits[codeunits(s) for s in seqs[variant]]
        meta_data[variant] = length(byte_seqs[variant])
    end

    @info meta_data
    @info "Total k-mer set" length(kmerset)

    return ClassificationModel.fitMulticlass(
        kmerset,
        meta_data,
        byte_seqs,
        RegionExtraction.regionsConjuction(masks),
        use_xg)
end

modelMeta(groupName, trainDir, fp, k, window, threshold, use_xg, kmers_path) = Dict{String,Any}(
    "group" => groupName,
    "k" => k,
    "window" => window,
    "threshold" => threshold,
    "classifier" => use_xg,
    "train_dir" => abspath(trainDir),
    "train_fingerprint" => fp,
    "kmers_file" => kmers_path,
    "created" => string(now()),
    "julia_version" => string(VERSION))

function packModel(meta, classes, hists, masks, model, forest)
    merge!(meta, Dict(
        "classes" => model.classes,
        "n_kmers" => length(model.kmerset),
        "windows" => length(model.regions),
        "final_len" => count_region_length(model.regions)))

    return (meta=meta, model=model, forest=forest,
        histograms=Dict(c => UInt16.(min.(h.hist, typemax(UInt16))) for (c, h) in zip(classes, hists)),
        masks=Dict(zip(classes, masks)))
end

function trainModel(
    trainDir::String,
    groupName::String,
    k::Union{Nothing,Int},
    window::Float32,
    threshold::Float16,
    use_xg::Bool;
    kmers_file::Union{Nothing,String}=nothing,
    reuse::Bool=true,
    save::Bool=true,
    model_dir::String=storeDir(groupName, "models")
)
    fp = DataIO.fingerprint(trainDir)
    kmers_table = nothing
    if !isnothing(kmers_file)
        kmers_table, kmeta = KmerExtraction.load_kmers(kmers_file)
        k = parse(Int, kmeta["k"])
        get(kmeta, "train_fingerprint", "") == fp ||
            @warn "K-mers were extracted from another training set" kmers_file get(kmeta, "train_dir", "?") trainDir
    end
    isnothing(k) && error("Provide -k or --kmers")

    path = modelFile(model_dir, groupName, k, window, threshold, use_xg, fp)
    if reuse && isnothing(kmers_file) && isfile(path)
        @info "Reusing model $path"
        return ClassificationModel.load_model(path), path
    end

    extract_time = @elapsed begin
        classes, seqs = DataIO.load_classes(trainDir)
        kmers_path = something(kmers_file, "")
        if isnothing(kmers_table)
            kmers_table, kmers_path = kmersFor(classes, seqs, trainDir, fp, groupName, k; reuse=reuse, save=save)
        end
        kmerset = KmerExtraction.kmerset(kmers_table)
        hists = RegionExtraction.class_histograms(kmerset, classes, seqs, window)
        masks = RegionExtraction.class_masks(hists, threshold)
    end
    fit_time = @elapsed begin
        model, forest = fitModel(kmerset, classes, seqs, masks, use_xg)
    end
    @info "Training time (s)" extract_time fit_time

    meta = modelMeta(groupName, trainDir, fp, k, window, threshold, use_xg, kmers_path)
    meta["extract_time"] = extract_time
    meta["fit_time"] = fit_time
    trained = packModel(meta, classes, hists, masks, model, forest)

    save || return trained, ""
    ClassificationModel.save_model(path, trained)
    @info "Model saved at $path"
    return trained, path
end

###########################################
################# FASE 3 - CLASSIFICATION ##########################

function evaluateModel(trained, args, groupName::String)
    greacClassification(
        trained,
        args["test-dir"],
        args["output-directory"],
        groupName,
        args["metric"],
        args["classifier"];
        rep=args["rep"],
        write_memberships=(!args["no-memberships"]),
        run_id=args["run-id"]
    )

    if !isnothing(args["output-directory"])
        outputdir = args["output-directory"]
        summary = summarizeBenchmark(
            shardFiles(outputdir, "benchmark_results_$groupName"),
            "$outputdir/benchmark_summary_$groupName.csv")
        @info "Benchmark summary:" first(summary, 1)
    end
end

function handle_classify(args, groupName::String)
    trained = ClassificationModel.load_model(args["model"])
    @info "Model $(args["model"])" trained.meta

    if !isnothing(args["test-dir"])
        evaluateModel(trained, args, groupName)
    elseif !isnothing(args["file"])
        greacClassificationFile(
            trained,
            args["file"],
            something(args["output-directory"], "."),
            groupName,
            args["metric"],
            args["classifier"]
        )
    else
        error("Provide --test-dir or --file")
    end
end

function greacClassificationFile(
    trained::NamedTuple,
    file_path::String,
    outputdir::String,
    groupName::String,
    metric::Union{Nothing,String},
    use_xg::Bool
)

    model::ClassificationModel.MultiClassModel = trained.model
    use_xg && isnothing(trained.forest) && error("Model was trained without --classifier: no random forest to use")

    kmerset::Vector{String} = collect(model.kmerset)
    kmer_index = ClassificationModel.feature_index(kmerset)
    regions::Vector{Tuple{Int,Int}} = model.regions

    forest = use_xg ? trained.forest : nothing
    classify = Base.Fix1(ClassificationModel.predict_membership, (model, metric, use_xg, forest))

    total = DataIO.countSequences(file_path)

    chunk_size = 10000
    chunk_init::Int = 1

    @info "Classyfing $total sequences:"
    classifications = Vector{Tuple{String,String,Dict{String,Float64}}}(undef, total)

    while chunk_init <= total

        chunk_end = min(chunk_init + chunk_size - 1, total)
        current_chunk_size = chunk_end - chunk_init + 1

        classeqs::Vector{Tuple{String,Base.CodeUnits}} = DataIO.loadCodeUnitsSequences(file_path, chunk_init, chunk_end)

        inner_classifications = Vector{Tuple{String,String,Dict{String,Float64}}}(undef, current_chunk_size)

        @floop for local_idx in 1:current_chunk_size
            id, seq::Base.CodeUnits = classeqs[local_idx]

            kmer_distribution, kmer_counts = ClassificationModel.sequence_kmer_distribution_optimized(
                regions, seq, kmer_index
            )
            # mesma dupla normalização do greacClassification (ver lá)
            # seq_distribution = kmer_distribution ./ length(kmerset)

            if !iszero(sum(seq_distribution))
                cl, memberships = classify((seq_distribution, seq, kmer_counts))
                inner_classifications[local_idx] = (id, cl, memberships)
            end
        end

        classifications[chunk_init:chunk_end] = inner_classifications

        @info "Chunk processed $chunk_init - $chunk_end"
        chunk_init = chunk_end + 1
    end

    PREDICTIONS = "$outputdir/predictions_$(groupName)_$(first(splitext(basename(file_path)))).csv"
    mkpath(outputdir)

    open(PREDICTIONS, "w") do io

        write(io, "id," * join(model.classes, ",") * ",predicted_label")

        for i in eachindex(classifications)
            # sequência sem k-mer do modelo nas regiões fica sem classificação
            isassigned(classifications, i) || continue
            id, cl, memberships = classifications[i]
            write(io, "\n$id," * join((round(memberships[c], digits=4) for c in model.classes), ",") * ",$cl")
        end
    end
    @info "Predictions saved at $PREDICTIONS"
end

function greacClassification(
    trained::NamedTuple,
    folderPath::String,
    outputdir::Union{Nothing,String},
    groupName::String,
    metric::Union{Nothing,String},
    use_xg::Bool;
    rep::Int=0,
    write_memberships::Bool=true,
    run_id::String=""
)

    model::ClassificationModel.MultiClassModel = trained.model
    wnwPercent = trained.meta["window"]
    k_len = trained.meta["k"]
    extract_time = get(trained.meta, "extract_time", NaN)
    fit_time = get(trained.meta, "fit_time", NaN)
    use_xg && isnothing(trained.forest) && error("Model was trained without --classifier: no random forest to use")

    y_true = String[]
    y_pred = String[]
    kmerset::Vector{String} = collect(model.kmerset)
    kmer_index = ClassificationModel.feature_index(kmerset)
    regions::Vector{Tuple{Int,Int}} = model.regions

    classification_probs = Dict{String,Vector{Tuple{String,String,Dict{String,Float64}}}}()
    # predict_raw predict_membership (model, metric)
    forest = use_xg ? trained.forest : nothing
    classify = Base.Fix1(ClassificationModel.predict_membership, (model, metric, use_xg, forest))

    classify_time = @elapsed for class in model.classes
        file_path::String = "$folderPath/$class"
        total = DataIO.countSequences(file_path)

        chunk_size = 10000
        chunk_init::Int = 1

        @info "Classyfing $class $total sequences:"
        classifications = Vector{Tuple{String,String,Dict{String,Float64}}}(undef, total)
        local_y_pred = String[]
        local_y_true = String[]

        while chunk_init <= total

            chunk_end = min(chunk_init + chunk_size - 1, total)
            current_chunk_size = chunk_end - chunk_init + 1

            classeqs::Vector{Tuple{String,Base.CodeUnits}} = DataIO.loadCodeUnitsSequences(file_path, chunk_init, chunk_end)

            inner_classifications = Vector{Tuple{String,String,Dict{String,Float64}}}(undef, current_chunk_size)
            inner_y_pred = Vector{String}(undef, current_chunk_size)

            @floop for local_idx in 1:current_chunk_size
                id, seq::Base.CodeUnits = classeqs[local_idx]

                kmer_distribution, kmer_counts = ClassificationModel.sequence_kmer_distribution_optimized(
                    regions, seq, kmer_index)
                # ponytail: BUG desde 0104241. sequence_kmer_distribution_optimized já
                # divide por |K| (o fitMulticlass usa assim); dividir de novo zera as
                # memberships gaussianas. Preservado no refactor; corrigir à parte.
                # seq_distribution = kmer_distribution ./ length(kmerset)

                if !iszero(sum(kmer_distribution))
                    cl, memberships = classify((kmer_distribution, seq, kmer_counts))
                    inner_classifications[local_idx] = (id, cl, memberships)
                    inner_y_pred[local_idx] = cl
                else
                    inner_y_pred[local_idx] = ""
                end
            end

            classifications[chunk_init:chunk_end] = inner_classifications

            for pred in inner_y_pred
                if !(pred == "")
                    push!(local_y_pred, pred)
                    push!(local_y_true, class)
                end
            end

            @info "Chunk processed $chunk_init - $chunk_end"
            chunk_init = chunk_end + 1
        end

        append!(y_pred, local_y_pred)
        append!(y_true, local_y_true)
        classification_probs[class] = classifications

    end

    n_test = length(y_pred)
    @info "Timing (s)" extract_time fit_time classify_time n_test

    results = compute_variant_metrics(model.classes, y_true, y_pred)


    @info "f1 = " results[:macro][:f1]

    if !isnothing(outputdir)
        mkpath(outputdir)
        # Um shard por job: dois jobs em nós diferentes não podem acrescentar ao
        # mesmo arquivo (append concorrente sobre NFS não é atômico)
        RESULTS_CSV = shardPath(outputdir, "benchmark_results_$groupName", run_id)
        MEMBERSHIPS = shardPath(outputdir, "classifications_$groupName", run_id)

        write_memberships && open(MEMBERSHIPS, "a") do io

            if filesize(MEMBERSHIPS) == 0
                types = join(model.classes, ",")
                write(io, "rep,id," * types * ",predicted_label,true_label")
            end
            for (key, value) in classification_probs
                for i in eachindex(value)
                    try
                        id, cl, classification = value[i]
                        line = "\n$rep,$id,"
                        # na ordem de model.classes, a mesma do cabeçalho: iterar o
                        # Dict punha cada membership sob a classe errada (ordem do hash)
                        for c in model.classes
                            line = line * "$(round(classification[c], digits=4)),"
                        end
                        line = line * "$cl,$key"
                        write(io, line)
                    catch e
                        # @warn "Erro encontrado: $e"
                        continue
                    end
                end
            end
        end

        open(RESULTS_CSV, "a") do io
            # Write header if file is empty/new
            if filesize(RESULTS_CSV) == 0
                types = join(model.classes, ",")
                write(io, "rep,wndwPercent,metric,windows,kmerset,final_len," * types * ",macro_f1,macro_precision,macro_recall,cm,k,extract_time,fit_time,classify_time,n_test,classify_time_per_seq\n")
            end

            cm = replace(string(results[:confusion_matrix]), "\n" => " | ")
            # indexado por model.classes, a mesma ordem do cabeçalho e da matriz de
            # confusão: iterar o Dict deixava o alinhamento por conta do hash
            perclass = join([results[:per_class][c][:f1] for c in model.classes], ",")
            # Create CSV line
            line = join([
                rep,
                escape_string(string(wnwPercent)),
                escape_string(string(metric)),
                length(model.regions),
                length(model.kmerset),
                escape_string(string(count_region_length(model.regions))),
                perclass,
                results[:macro][:f1],
                results[:macro][:precision],
                results[:macro][:recall],
                cm,
                k_len,
                extract_time,
                fit_time,
                classify_time,
                n_test,
                n_test == 0 ? NaN : classify_time / n_test
            ], ",")

            write(io, line * "\n")
        end

        # Report.generate_report_pdf(
        #     wnwPercent,
        #     groupName,
        #     model,
        #     outputdir,
        #     results)
    end
    return (
        f1=results[:macro][:f1],
        precision=results[:macro][:precision],
        recall=results[:macro][:recall],
        classify_time=classify_time,
        n_test=n_test,
        windows=length(model.regions),
        kmerset=length(model.kmerset),
        final_len=count_region_length(model.regions)
    )
end

function compute_variant_metrics(
    variants::Vector{String},
    y_true::Vector{String},
    y_pred::Vector{String}
)
    n_classes = length(variants)

    length(y_true) == length(y_pred) || error("Input vectors must have the same length")
    all(v in variants for v in y_true) || error("Invalid variant in y_true")
    all(v in variants for v in y_pred) || error("Invalid variant in y_pred")

    # Create confusion matrix
    class_idx = Dict(v => i for (i, v) in enumerate(variants))
    cm = zeros(Int, n_classes, n_classes)

    for (t, p) in zip(y_true, y_pred)
        i = class_idx[t]
        j = class_idx[p]
        cm[i, j] += 1
    end

    metrics = Dict{String,Dict}()

    total_tp = 0
    total_fp = 0
    total_fn = 0

    for (i, variant) in enumerate(variants)
        tp = cm[i, i]
        fp = sum(cm[:, i]) - tp
        fn = sum(cm[i, :]) - tp

        # For micro metrics
        total_tp += tp
        total_fp += fp
        total_fn += fn

        precision = (tp + fp) == 0 ? 0.0 : tp / (tp + fp)
        recall = (tp + fn) == 0 ? 0.0 : tp / (tp + fn)
        f1 = (precision + recall) ≈ 0.0 ? 0.0 : 2 * ((precision * recall) / (precision + recall))
        support = sum(cm[i, :])

        metrics[variant] = Dict(
            :precision => round(precision, digits=4),
            :recall => round(recall, digits=4),
            :f1 => round(f1, digits=4),
            :support => support
        )
    end

    macro_precision = mean([m[:precision] for m in values(metrics)])
    macro_recall = mean([m[:recall] for m in values(metrics)])
    macro_f1 = mean([m[:f1] for m in values(metrics)])

    # micro_precision = (total_tp + total_fp) == 0 ? 0.0 : total_tp / (total_tp + total_fp)
    # micro_recall = (total_tp + total_fn) == 0 ? 0.0 : total_tp / (total_tp + total_fn)
    # micro_f1 = (micro_precision + micro_recall) ≈ 0.0 ? 0.0 :
    #            2 * ((micro_precision * micro_recall) / (micro_precision + micro_recall))

    return Dict(
        :confusion_matrix => cm,
        :classes => variants,
        :per_class => metrics,
        :macro => Dict(
            :precision => round(macro_precision, digits=4),
            :recall => round(macro_recall, digits=4),
            :f1 => round(macro_f1, digits=4)
        ),
        # :micro => Dict(
        #     :precision => round(micro_precision, digits=4),
        #     :recall => round(micro_recall, digits=4),
        #     :f1 => round(micro_f1, digits=4)
        # )
    )
end
###########################################
################# UTILS ##########################
# Reused artefact, identified by parameters
storeDir(groupName::String, kind::String) = joinpath(homedir(), ".project_cache", groupName, kind)

kmersFile(dir, groupName, k, fp) = joinpath(dir, "kmers_$(groupName)_k$(k)_$(first(fp, 12)).parquet")

modelFile(dir, groupName, k, window, threshold, use_xg, fp) = joinpath(dir,
    "model_$(groupName)_k$(k)_w$(window)_t$(threshold)$(use_xg ? "_rf" : "")_$(first(fp, 12)).jls")


# Agrega todas as repetições já gravadas: média e desvio padrão por combinação.
# std de uma única repetição é NaN por definição.
# Shards de um sweep: o arquivo base mais os .part-<run-id> de jobs paralelos.
# Os arquivados (parameter_sweep_<grupo>_<timestamp>.csv) ficam de fora.
function shardFiles(output_dir::String, base::String)
    return [joinpath(output_dir, f) for f in readdir(output_dir)
                                        if f == "$base.csv" || (startswith(f, "$base.part-") && endswith(f, ".csv"))]
end

sweepShards(output_dir::String, groupName::String) =
    shardFiles(output_dir, "parameter_sweep_$(groupName)")

# Nome do arquivo deste job: com run-id, cada job escreve seu próprio shard
shardPath(output_dir::String, base::String, run_id::String) =
    isempty(run_id) ? "$(output_dir)/$(base).csv" : "$(output_dir)/$(base).part-$(run_id).csv"

function summarizeSweep(shards::Vector{String}, summary_filename::String)
    all_runs = reduce(vcat, CSV.read(f, DataFrame) for f in shards)

    summary = combine(
        groupby(all_runs, [:window, :threshold, :kmer, :metric]),
        nrow => :reps,
        [:f1_score, :precision, :recall,
            :extract_time, :fit_time, :classify_time] .=> mean,
        [:f1_score, :precision, :recall,
            :extract_time, :fit_time, :classify_time] .=> std
    )

    sort!(summary, :f1_score_mean, rev=true)
    CSV.write(summary_filename, summary)
    return summary
end

# "[1 2; 3 4]" (como o benchmark grava) de volta para matriz
function parseConfusionMatrix(text::AbstractString)::Matrix{Int}
    rows = split(strip(String(text), ['[', ']', ' ']), r";|\|")
    rows = [r for r in rows if !isempty(strip(r))]
    return reduce(vcat, [permutedims(parse.(Int, split(strip(r)))) for r in rows])
end

formatMatrix(m) = replace(string(m), "\n" => " | ")

# Agrega as execuções do benchmark: média e desvio de cada métrica e de cada
# tempo, e as matrizes de confusão somadas (soma e média por execução).
function summarizeBenchmark(shards::Vector{String}, summary_csv::String)
    runs = reduce(vcat, CSV.read(f, DataFrame) for f in shards)

    group_cols = intersect(["wndwPercent", "metric", "k"], names(runs))
    num_cols = [n for n in names(runs)
                      if n ∉ group_cols && n != "rep" && eltype(runs[!, n]) <: Union{Missing,Real}]

    summary = combine(
        groupby(runs, group_cols),
        nrow => :runs,
        ([c => mean => "$(c)_mean" for c in num_cols])...,
        ([c => std => "$(c)_std" for c in num_cols])...,
        :cm => (v -> formatMatrix(sum(parseConfusionMatrix.(v)))) => :cm_sum,
        :cm => (v -> formatMatrix(round.(sum(parseConfusionMatrix.(v)) ./ length(v), digits=2))) => :cm_mean,
    )

    CSV.write(summary_csv, summary)
    return summary
end

function count_region_length(regions)::Int
    total_length = 0
    for (i, e) in regions
        total_length += e - i
    end
    return total_length
end

function fitParameters(
    args,
    groupName::String,
    window::Float32,
    no_cache::Bool
)
    k_list::Vector{Int} = args["k-list"]
    window_max::Float32 = args["window-max"]
    window_step::Float32 = args["window-step"]
    threshold_min::Float16 = args["threshold-min"]
    threshold_max::Float16 = args["threshold-max"]
    threshold_step::Float16 = args["threshold-step"]

    current_metric = "manhattan"
    best = (f1=-1.0, window=window, threshold=threshold_min, kmer=first(k_list))

    results = DataFrame(
        timestamp=DateTime[],
        rep=Int[],
        window=Float32[],
        threshold=Float16[],
        kmer=Int[],
        metric=String[],
        f1_score=Float64[],
        precision=Float64[],
        recall=Float64[],
        windows=Int[],
        kmerset=Int[],
        final_len=Int[],
        extract_time=Float64[],
        fit_time=Float64[],
        classify_time=Float64[],
        n_test=Int[]
    )

    rep::Int = args["rep"]
    output_dir = "./output-sweep-$groupName"
    mkpath(output_dir)
    # nome fixo: as repetições acumulam no mesmo arquivo para a agregação
    # Um shard por job: dois jobs em nós diferentes não podem acrescentar ao mesmo
    # arquivo (append concorrente sobre NFS não é atômico). O summary junta todos.
    run_id::String = args["run-id"]
    csv_filename = isempty(run_id) ?
                   "$(output_dir)/parameter_sweep_$(groupName).csv" :
                   "$(output_dir)/parameter_sweep_$(groupName).part-$(run_id).csv"
    summary_filename = "$(output_dir)/parameter_summary_$(groupName).csv"


    w0, w1, wstep = round.(Float64.((window, window_max, window_step)), sigdigits=6)
    @info w0, w1, wstep
    t0, t1, tstep = round.(Float64.((threshold_min, threshold_max, threshold_step)), digits=3)
    n_windows = floor(Int, round((w1 - w0) / wstep, digits=10)) + 1
    n_thresholds = floor(Int, round((t1 - t0) / tstep, digits=10)) + 1

    # O treino é lido uma vez, os k-mers saem uma vez por k e os histogramas uma
    # vez por (k, janela): só máscara, fit e classificação rodam por threshold
    trainDir::String = args["train-dir"]
    load_time = @elapsed begin
        classes, seqs = DataIO.load_classes(trainDir)
        fp = DataIO.fingerprint(trainDir)
    end

    for kmer in k_list
        local kmerset, kmers_path, kmer_time
        try
            kmer_time = @elapsed begin
                kmers_table, kmers_path = kmersFor(classes, seqs, trainDir, fp, groupName, kmer;
                    reuse=(!no_cache), save=(!no_cache))
                kmerset = KmerExtraction.kmerset(kmers_table)
            end
        catch e
            @error "K-mer extraction failed" kmer exception = (e, catch_backtrace())
            continue
        end

        for wi in 0:(n_windows-1)
            window = Float32(round(w0 + wi * wstep, sigdigits=6))
            @info ">> Window " window

            local hists, hist_time
            try
                hist_time = @elapsed hists = RegionExtraction.class_histograms(kmerset, classes, seqs, window)
            catch e
                @error "Histogram failed" window kmer exception = (e, catch_backtrace())
                continue
            end

            for ti in 0:(n_thresholds-1)
                threshold = Float16(round(t0 + ti * tstep, digits=3))

                @info ">> Iteration" window threshold kmer

                try
                    mask_time = @elapsed masks = RegionExtraction.class_masks(hists, threshold)
                    fit_time = @elapsed begin
                        model, forest = fitModel(kmerset, classes, seqs, masks, args["classifier"])
                    end

                    # extract_time é o custo de uma extração isolada (leitura do treino +
                    # k-mers + histograma + máscara): as partes reusadas são medidas uma
                    # vez e repetidas em todas as linhas que as usam
                    extract_time = load_time + kmer_time + hist_time + mask_time

                    meta = modelMeta(groupName, trainDir, fp, kmer, window, threshold, args["classifier"], kmers_path)
                    meta["extract_time"] = extract_time
                    meta["fit_time"] = fit_time

                    r = greacClassification(
                        packModel(meta, classes, hists, masks, model, forest),
                        args["test-dir"],
                        nothing,
                        groupName,
                        current_metric,
                        args["classifier"]
                    )

                    push!(results, (
                        now(),
                        rep,
                        window,
                        threshold,
                        kmer,
                        current_metric,
                        r.f1,
                        r.precision,
                        r.recall,
                        r.windows,
                        r.kmerset,
                        r.final_len,
                        extract_time,
                        fit_time,
                        r.classify_time,
                        r.n_test
                    ))

                    # grava a cada iteração: o sweep é longo, uma falha no meio
                    # não pode levar junto as combinações já medidas
                    CSV.write(csv_filename, DataFrame(last(results));
                        append=isfile(csv_filename) && filesize(csv_filename) > 0)

                    if r.f1 > best.f1
                        best = (f1=r.f1, window=window, threshold=threshold, kmer=kmer)
                        @info "New Best:" best
                    end

                catch e
                    @error "Error during iteraction" exception = (e, catch_backtrace())
                end
            end
        end
    end

    @info "Best of this rep:" best

    summary = summarizeSweep(sweepShards(output_dir, groupName), summary_filename)
    @info "Reports:" csv_filename summary_filename
    @info "Top combinations (mean over reps):" first(summary, min(5, nrow(summary)))

    return (
        f1=best.f1,
        window=best.window,
        threshold=best.threshold,
        kmer=best.kmer,
        metric=current_metric,
        all_results=results
    )
end


function handle_benchmark(args, groupName::String, window::Float32, no_cache::Bool)
    @info "Starting benchmark" args window groupName
    trained, _ = trainModel(
        args["train-dir"],
        groupName,
        args["k-len"],
        window,
        args["threshold"],
        args["classifier"];
        kmers_file=args["kmers"],
        reuse=(!no_cache),
        save=(!no_cache)
    )

    @info "Starting classification evaluation"
    evaluateModel(trained, args, groupName)
end


function handle_fasta_regions(args, groupName::String)
    trained = ClassificationModel.load_model(args["model"])
    regions::Vector{Tuple{Int,Int}} = trained.model.regions
    input::Union{Nothing,String} = args["input"]

    if !isnothing(input)
        outdir = something(args["output-directory"], rstrip(input, '/') * "_reduced")
        abspath(outdir) == abspath(input) && error("Output dir must differ from the input dir: $input")
        mkpath(outdir)
        for f in readdir(input)
            isfile(joinpath(input, f)) || continue
            DataIO.createFastaRegionFile(joinpath(input, f), joinpath(outdir, f), regions)
        end
        @info "Reduced FASTA files saved at: $outdir"
    end

    REGIONS = "regions_$groupName.bed"

    open(REGIONS, "w") do io
        for (init_pos, end_pos) in regions
            write(io, "\n$groupName\t$init_pos\t$end_pos")
        end
    end

    @info "Region BED file saved at: $REGIONS"

end
###########################################
################# MAIN ##########################

function add_benchmark_args!(settings)
    s = settings["benchmark"]
    @add_arg_table! s begin
        "--train-dir"
        help = "Training dataset path"
        required = true
        "-k", "--k-len"
        help = "K-mer K value (not needed with --kmers)"
        arg_type = Int
        "--kmers"
        help = "K-mer table from extract-kmers (.parquet); skips k-mer extraction"
        "-m", "--metric"
        help = "Metric used for classification"
        required = false
        range_tester = (x -> x in ["manhattan", "euclidian", "chisquared", "mahalanobis", "kld"])
        "--test-dir"
        help = "Test dataset path"
        required = true
        "--threshold"
        help = "Window theshold consideration"
        arg_type = Float16
        default = Float16(0.8)
        "-o", "--output-directory"
        help = "Where the files go"
        required = false
        "--classifier"
        help = "Classify sequences using Random Forest"
        action = :store_true
        "--rep"
        help = "Repetition id, written to the results CSV"
        arg_type = Int
        default = 1
        "--no-memberships"
        help = "Skip classifications_<group>.csv (one line per sequence per run)"
        action = :store_true
        "--run-id"
        help = "Job id: writes to its own benchmark_results_<group>.part-<run-id>.csv"
        arg_type = String
        default = ""
    end
end

function add_extract_kmers_args!(settings)
    s = settings["extract-kmers"]
    @add_arg_table! s begin
        "--train-dir"
        help = "Training dataset path"
        required = true
        "-k", "--k-len"
        help = "K-mer K value"
        required = true
        arg_type = Int
        "-o", "--output-directory"
        help = "Where the k-mer table goes (default: ~/.project_cache/<group>/kmers)"
        required = false
    end
end

function add_train_args!(settings)
    s = settings["train"]
    @add_arg_table! s begin
        "--train-dir"
        help = "Training dataset path"
        required = true
        "-k", "--k-len"
        help = "K-mer K value (not needed with --kmers)"
        arg_type = Int
        "--kmers"
        help = "K-mer table from extract-kmers (.parquet); skips k-mer extraction"
        "--threshold"
        help = "Window theshold consideration"
        arg_type = Float16
        default = Float16(0.8)
        "--classifier"
        help = "Also train the Random Forest"
        action = :store_true
        "-o", "--output-directory"
        help = "Where the model goes (default: ~/.project_cache/<group>/models)"
        required = false
    end
end

function add_classify_args!(settings)
    s = settings["classify"]
    @add_arg_table! s begin
        "--model"
        help = "Trained model (.jls) from train or benchmark"
        required = true
        "--test-dir"
        help = "Labelled test dataset (one FASTA per class): writes the benchmark CSVs"
        "--file"
        help = "Unlabelled FASTA: writes predictions_<group>_<fasta name>.csv"
        "-m", "--metric"
        help = "Metric used for classification"
        required = false
        range_tester = (x -> x in ["manhattan", "euclidian", "chisquared", "mahalanobis", "kld"])
        "-o", "--output-directory"
        help = "Where the files go"
        required = false
        "--classifier"
        help = "Classify sequences using the model's Random Forest"
        action = :store_true
        "--rep"
        help = "Repetition id, written to the results CSV"
        arg_type = Int
        default = 1
        "--no-memberships"
        help = "Skip classifications_<group>.csv (one line per sequence per run)"
        action = :store_true
        "--run-id"
        help = "Job id: writes to its own benchmark_results_<group>.part-<run-id>.csv"
        arg_type = String
        default = ""
    end
end

function add_fit_parameters_args!(settings)
    s = settings["fit-parameters"]
    @add_arg_table! s begin
        "--train-dir"
        help = "Training dataset path"
        required = true
        "--test-dir"
        help = "Test dataset path"
        required = true
        "-k", "--k-list"
        help = "K-mer K values to sweep"
        required = true
        arg_type = Int
        nargs = '+'
        "--window-max"
        help = "Sweep window upper bound (start comes from -w)"
        arg_type = Float32
        default = Float32(0.003)
        "--window-step"
        arg_type = Float32
        default = Float32(0.0005)
        "--threshold-min"
        arg_type = Float16
        default = Float16(0.5)
        "--threshold-max"
        arg_type = Float16
        default = Float16(0.8)
        "--threshold-step"
        arg_type = Float16
        default = Float16(0.05)
        "--rep"
        help = "Repetition id, written to the CSV so reps can be aggregated"
        arg_type = Int
        default = 1
        "--run-id"
        help = "Job id: writes to its own parameter_sweep_<group>.part-<run-id>.csv"
        arg_type = String
        default = ""
        "--classifier"
        help = "Classify sequences using Random Forest"
        action = :store_true
    end
end

function add_fasta_regions_args!(settings)
    s = settings["fasta-regions"]
    @add_arg_table! s begin
        "--model"
        help = "Trained model (.jls) whose regions are kept"
        required = true
        "-i", "--input"
        help = "Dataset dir (one FASTA per class) to reduce to the model regions"
        required = false
        "-o", "--output-directory"
        help = "Where the reduced FASTA files go, same file names (default: <input>_reduced)"
        required = false
    end
end

function julia_main()::Cint

    settings = ArgParseSettings(
        description="Genome Regions Extractor and Classifier",
        version="0.1",
        add_version=true
    )

    # Global options (apply to all commands)
    @add_arg_table! settings begin
        "--no-cache"
        help = "Do not reuse saved k-mers/models; benchmark and fit-parameters also keep everything in memory"
        action = :store_true
        "--group-name"
        help = "Process Group Name"
        required = true
        arg_type = String
        "-w", "--window"
        help = "Sliding window percent size (train, benchmark, fit-parameters)"
        arg_type = Float32
        required = false
    end

    # Create subcommand structure
    @add_arg_table! settings begin
        ("benchmark", action=:command,
            help="extract-kmers + train + classify on a test dir, printing the confusion matrix")
        ("extract-kmers", action=:command,
            help="Step 1: exclusive k-mers of the training set, saved as a Parquet table")
        ("train", action=:command,
            help="Step 2: regions from the k-mer set and the trained model, saved as a file")
        ("classify", action=:command,
            help="Step 3: classify a test dir or a FASTA file with a trained model")
        ("fit-parameters", action=:command,
            help="Fit better params")
        ("fasta-regions", action=:command,
            help="Reduce a dataset to the regions of a trained model (FASTA + BED)")
    end

    # Add arguments for each subcommand
    add_benchmark_args!(settings)
    add_extract_kmers_args!(settings)
    add_train_args!(settings)
    add_classify_args!(settings)
    add_fit_parameters_args!(settings)
    add_fasta_regions_args!(settings)
    parsed_args = parse_args(settings)


    try
        command = parsed_args["%COMMAND%"]
        args = parsed_args[command]
        groupName::String = parsed_args["group-name"]
        window::Union{Nothing,Float32} = parsed_args["window"]
        no_cache::Bool = parsed_args["no-cache"]

        command in ("benchmark", "train", "fit-parameters") && isnothing(window) &&
            error("-w/--window is required for $command")

        if command == "fit-parameters"
            fitParameters(args, groupName, window, no_cache)
        elseif command == "extract-kmers"
            handle_extract_kmers(args, groupName, no_cache)
        elseif command == "train"
            handle_train(args, groupName, window, no_cache)
        elseif command == "benchmark"
            handle_benchmark(args, groupName, window, no_cache)
        elseif command == "classify"
            handle_classify(args, groupName)
        elseif command == "fasta-regions"
            handle_fasta_regions(args, groupName)
        end
    catch e
        @error "Error processing command" exception = (e, catch_backtrace())
        return 1
    end
    return 0
end
end


if abspath(PROGRAM_FILE) == @__FILE__
    exit(GREAC.julia_main())
end
