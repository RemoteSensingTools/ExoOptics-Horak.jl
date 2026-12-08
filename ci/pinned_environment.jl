# Candidate CI support. This file does not authorize a dependency adoption.
module PinnedCandidateCI

using Pkg
using TOML
using SHA
using UUIDs
using Dates

const EXO_UUID = UUID("ad946174-50a3-4462-9d23-de9901880a64")
const QUADRATURE_UUID = UUID("442a2c76-b920-505d-bb47-c5924d526838")
const NATIVE_UUID = UUID("7ba11eeb-0a61-4a04-a413-bf612cc2007e")
const NATIVE_URL = "https://github.com/RemoteSensingTools/vSmartMOM.jl.git"
const NATIVE_REVISION = "6af6e0c2953e90d86007ee0233d45663fc78d9d9"
const NATIVE_TREE = "03ec82b8beb8a346de1437db5a4dfef000d73ddb"

filehash(path) = bytes2hex(open(sha256,path))
inside(path,root) = path == root || startswith(path,root*"/")

function preflight(package_path, environment_path; require_uncached_packages=true)
    root = realpath(package_path)
    project_path = joinpath(root,"Project.toml")
    isfile(project_path) && !islink(project_path) ||
        throw(ArgumentError("expected a regular selected-package Project.toml"))
    project = TOML.parsefile(project_path)
    get(project,"name",nothing) == "ExoOptics" &&
        get(project,"uuid",nothing) == string(EXO_UUID) ||
        throw(ArgumentError("expected the selected ExoOptics package"))
    deps = get(project,"deps",Dict())
    Set(keys(deps)) == Set(["FastGaussQuadrature","vSmartMOM"]) &&
        deps["FastGaussQuadrature"] == string(QUADRATURE_UUID) &&
        deps["vSmartMOM"] == string(NATIVE_UUID) ||
        throw(ArgumentError("CI requires the reviewed minimal package, not the full development repository"))
    get(get(project,"compat",Dict()),"vSmartMOM",nothing) == "=2.2.0" ||
        throw(ArgumentError("this separate candidate CI recipe requires native RT =2.2.0"))
    haskey(project,"sources") && throw(ArgumentError("unexpected dependency source overrides"))
    for name in ("Manifest.toml","Manifest-v$(VERSION.major).$(VERSION.minor).toml")
        path = joinpath(root,name)
        (ispath(path) || islink(path)) &&
            throw(ArgumentError("do not seed candidate CI with a checked-in root Manifest"))
    end
    isfile(joinpath(root,"src","ExoOptics.jl")) &&
        isfile(joinpath(root,"test","runtests.jl")) ||
        throw(ArgumentError("selected package entry point and tests are required"))
    target = abspath(environment_path)
    (ispath(target) || islink(target)) &&
        throw(ArgumentError("test environment already exists, preserve the previous attempt"))
    parent = realpath(dirname(target))
    inside(parent,root) && throw(ArgumentError("test environment must be outside the source tree"))
    length(DEPOT_PATH) == 1 && LOAD_PATH == ["@","@stdlib"] ||
        throw(ArgumentError("use one explicit depot and JULIA_LOAD_PATH=@:@stdlib"))
    depot = abspath(only(DEPOT_PATH))
    islink(depot) && throw(ArgumentError("the test depot must not link to a personal cache"))
    ispath(depot) && !isdir(depot) &&
        throw(ArgumentError("the test depot path is not a directory"))
    get(ENV,"CUDA_VISIBLE_DEVICES",nothing) == "" ||
        throw(ArgumentError("CPU candidate CI requires CUDA_VISIBLE_DEVICES to be explicitly empty"))
    if require_uncached_packages
        for name in ("packages","artifacts","registries","clones","dev","environments")
            path = joinpath(depot,name)
            (islink(path) || (isdir(path) && !isempty(readdir(path))) ||
             (ispath(path) && !isdir(path))) &&
                throw(ArgumentError("candidate CI requires no prior external package cache: $name"))
        end
    end
    return (;root,target,depot,project_path,project_hash=filehash(project_path),
             require_uncached_packages)
end

function verify_native(info, depot_path)
    info.name == "vSmartMOM" && info.version == v"2.2.0" &&
        info.is_tracking_repo && !info.is_tracking_path && info.is_pinned &&
        info.git_source == NATIVE_URL && info.git_revision == NATIVE_REVISION &&
        string(info.tree_hash) == NATIVE_TREE ||
        throw(ArgumentError("native dependency identity, source pin or version differs"))
    isdir(info.source) && !islink(info.source) ||
        throw(ArgumentError("installed native source is missing or linked"))
    source = realpath(info.source)
    inside(source,realpath(depot_path)) ||
        throw(ArgumentError("native source must come from the explicit test depot"))
    bytes2hex(Pkg.GitTools.tree_hash(source)) == NATIVE_TREE ||
        throw(ArgumentError("installed native files differ from the pinned public tree"))
    return source
end

function source_origins(packages, root, depot)
    runtime = realpath(joinpath(Sys.BINDIR,".."))
    origins = Dict{String,Any}[]
    for (uuid,info) in packages
        source = realpath(info.source)
        origin = if source == root
            uuid == EXO_UUID || error("unexpected package uses the selected source path")
            "selected_source"
        elseif inside(source,depot)
            "test_depot"
        elseif inside(source,runtime)
            "Julia_runtime"
        else
            error("package $(info.name) is outside the selected source/depot/runtime")
        end
        push!(origins,Dict("name"=>info.name,"origin"=>origin))
    end
    return sort!(origins;by=x->x["name"])
end

"""
    setup(package_path, new_environment; require_uncached_packages=true)

Install the reviewed public RT commit and selected package in a NEW test
environment without modifying the package Project or using a source Manifest.
Verify the native version, repository, full revision, Git tree and source
origins, then run strict precompilation. No RT or physical-data example runs.

The false option is for explicitly labeled cached local diagnostics only.
The standalone CI command always requires uncached external packages. Package
versions other than the native pin are resolved under this Julia runtime and
the selected Project constraints, then recorded, not assumed identical to a
previous environment. A separate test process uses the returned environment.
"""
function setup(package_path, environment_path; require_uncached_packages=true)
    context = preflight(package_path,environment_path;require_uncached_packages)
    (;root,target,depot,project_path,project_hash) = context
    mkdir(target)
    chmod(target,0o700)
    record_path = joinpath(target,"CANDIDATE_CI_SETUP.toml")
    record = Dict{String,Any}("kind"=>"CANDIDATE_CI_SETUP_NOT_SCIENTIFIC_QUALIFICATION",
        "started_utc"=>string(now(UTC)),"julia_version"=>string(VERSION),
        "native_url"=>NATIVE_URL,"native_revision"=>NATIVE_REVISION,
        "native_tree"=>NATIVE_TREE,"uncached_external_packages_required"=>require_uncached_packages,
        "public_dependency_adopted"=>false,"CI_run_proven"=>false,
        "installed"=>false,"source_verified"=>false,"precompiled"=>false,"phase"=>"activate")
    save() = open(io->TOML.print(io,record;sorted=true),record_path,"w")
    save()
    try
        mkpath(depot)
        Pkg.activate(target)
        record["phase"] = "install_public_pin"
        save()
        Pkg.add(Pkg.PackageSpec(url=NATIVE_URL,rev=NATIVE_REVISION))
        Pkg.pin(Pkg.PackageSpec(name="vSmartMOM"))
        Pkg.develop(Pkg.PackageSpec(path=root))
        Pkg.add(Pkg.PackageSpec(name="Test"))
        Pkg.instantiate()
        record["installed"] = true
        record["phase"] = "verify_source"
        save()
        packages = Pkg.dependencies()
        record["native_source"] = verify_native(packages[NATIVE_UUID],depot)
        record["source_origins"] = source_origins(packages,root,realpath(depot))
        record["source_verified"] = true
        graph = TOML.parsefile(joinpath(target,"Manifest.toml"))
        record["phase"] = "strict_precompile"
        save()
        Pkg.precompile(;strict=true)
        graph == TOML.parsefile(joinpath(target,"Manifest.toml")) ||
            error("precompilation changed the resolved dependency graph")
        verify_native(Pkg.dependencies()[NATIVE_UUID],depot)
        filehash(project_path) == project_hash || error("package Project was modified")
        record["project_sha256"] = filehash(joinpath(target,"Project.toml"))
        record["manifest_sha256"] = filehash(joinpath(target,"Manifest.toml"))
        record["selected_project_sha256"] = project_hash
        record["precompiled"] = true
        record["phase"] = "setup_complete_tests_not_run"
        return target
    catch err
        record["error_type"] = string(typeof(err))
        record["error"] = sprint(showerror,err)
        rethrow()
    finally
        record["finished_utc"] = string(now(UTC))
        save()
    end
end

function main(args)
    length(args) == 1 || throw(ArgumentError("Usage: pinned_environment.jl NEW_TEST_ENVIRONMENT"))
    root = normpath(joinpath(@__DIR__,".."))
    realpath(Base.active_project()) == realpath(joinpath(root,"Project.toml")) ||
        throw(ArgumentError("activate the selected package with --project=."))
    setup(root,only(args))
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end

end
