# Check das 3 etapas no HBV do tutorial (de GREAC/): julia -t 4 --project test/runtests.jl
using Test
include(joinpath(@__DIR__, "..", "src", "GREAC.jl"))
using .GREAC: DataIO, KmerExtraction, ClassificationModel

# O tarball traz o layout antigo (train/kmers/<C>/<C>.fasta): achata para um FASTA por classe
data = mktempdir()
run(`tar -xzf $(joinpath(@__DIR__, "..", "..", "study-cases", "HBV", "HBV_tutorial.tar.gz")) -C $data`)
train = mkpath(joinpath(data, "flat"))
for c in readdir(joinpath(data, "train", "kmers"))
    cp(joinpath(data, "train", "kmers", c, "$c.fasta"), joinpath(train, "$c.fasta"))
end
test = joinpath(data, "test")

@testset "GREAC pipeline" begin
    classes, seqs = DataIO.load_classes(train)
    fp = DataIO.fingerprint(train)
    @test_throws ErrorException KmerExtraction.get_exclusive_kmers(KmerExtraction.MAX_K + 1, classes, seqs)

    # etapa 1: o arquivo devolve a mesma tabela e os mesmos metadados
    table, meta = GREAC.kmerTable(classes, seqs, train, fp, "test", 6)
    kpath = KmerExtraction.save_kmers(joinpath(data, "k6.parquet"), table, meta)
    table2, meta2 = KmerExtraction.load_kmers(kpath)
    @test isequal(table2, table)
    @test meta2 == meta
    @test !isempty(KmerExtraction.kmerset(table))

    # etapa 2: treinar a partir do arquivo dá o mesmo modelo que em memória
    mem, _ = GREAC.trainModel(train, "test", 6, 0.002f0, Float16(0.7), false; reuse=false, save=false)
    file, _ = GREAC.trainModel(train, "test", nothing, 0.002f0, Float16(0.7), false; kmers_file=kpath, save=false)
    @test file.model.kmerset == mem.model.kmerset
    @test file.model.regions == mem.model.regions
    @test file.model.class_string_probs == mem.model.class_string_probs

    # etapa 3: o modelo salvo classifica igual ao que ficou em memória
    mpath = ClassificationModel.save_model(joinpath(data, "m.jls"), mem)
    r_mem = GREAC.greacClassification(mem, test, nothing, "test", nothing, false)
    r_file = GREAC.greacClassification(ClassificationModel.load_model(mpath), test, nothing, "test", nothing, false)
    no_time(r) = Base.structdiff(r, NamedTuple{(:classify_time,)})
    @test no_time(r_file) == no_time(r_mem)
    @test_throws ErrorException GREAC.greacClassification(mem, test, nothing, "test", nothing, true)
end
