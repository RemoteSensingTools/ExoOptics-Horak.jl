using Downloads, SHA, TOML

function fetch(data_dir)
    records=TOML.parsefile(joinpath(@__DIR__,"jupiter_inputs.toml"))["data"]
    mkpath(data_dir)
    for key in sort!(collect(keys(records)))
        input=records[key]
        file=joinpath(data_dir,input["file"])
        if isfile(file)
            bytes2hex(open(sha256,file))==input["sha256"] || error("Existing input does not match: $file")
            continue
        end
        mktempdir(data_dir) do dir
            temp=joinpath(dir,"download")
            println("Downloading ",input["url"])
            Downloads.download(input["url"],temp;timeout=1800)
            bytes2hex(open(sha256,temp))==input["sha256"] ||
                error("Upstream did not serve the recorded bytes for $(input["file"])")
            mv(temp,file)
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 && ARGS[1]=="--accept-source-terms" ||
        error("Review the source terms, then run: fetch_inputs.jl --accept-source-terms DATA_DIRECTORY")
    fetch(ARGS[2])
end
