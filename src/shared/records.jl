module RecordIO

using JSON3
export save_record, read_record, save_text, read_text, progress_text, poll_record, transient_read_error

function replace_record(temporary,path)
    if !Sys.iswindows()
        Base.Filesystem.rename(temporary,path)
        return
    end
    source=transcode(UInt16,abspath(temporary)*"\0")
    target=transcode(UInt16,abspath(path)*"\0")
    deadline=time()+2
    while true
        ok,code=GC.@preserve source target begin
            ok=ccall((:MoveFileExW,"kernel32"),Int32,(Ptr{UInt16},Ptr{UInt16},UInt32),
                pointer(source),pointer(target),UInt32(0x1|0x8))
            code=ok==0 ? ccall((:GetLastError,"kernel32"),UInt32,()) : UInt32(0)
            (ok,code)
        end
        ok!=0 && return
        code in (5,32,33) && time()<deadline || error("Cannot replace record $path: Windows error $code")
        sleep(0.02)
    end
end

function save_snapshot(writer,path)
    mkpath(dirname(path))
    temporary,io=mktemp(dirname(path))
    try
        writer(io)
        close(io)
        replace_record(temporary,path)
    finally
        isopen(io) && close(io)
        isfile(temporary) && rm(temporary)
    end
    return nothing
end

save_record(path,record)=save_snapshot(io -> JSON3.write(io,record),path)

save_text(path,value)=save_snapshot(io -> write(io,value),path)

function transient_read_error(value)
    Sys.iswindows() || return false
    value isa SystemError && return value.errnum in (1,2,13,16)
    value isa Base.IOError && return value.code in (Base.UV_EPERM,Base.UV_ENOENT,Base.UV_EACCES,Base.UV_EBUSY)
    return false
end

function read_text(path;reader=p -> read(p,String),attempts=40,delay=0.05,pause=sleep)
    attempts>0 && delay>=0 || throw(ArgumentError("Invalid file read retry budget"))
    for attempt in 1:attempts
        try
            return reader(path)
        catch value
            transient_read_error(value) && attempt<attempts || rethrow()
            pause(delay)
        end
    end
    error("File read retry budget exhausted")
end

read_record(path;kwargs...)=JSON3.read(read_text(path;kwargs...), Dict{String,Any})

function progress_text(path,fallback;kwargs...)
    try
        return read_text(path;kwargs...)
    catch value
        transient_read_error(value) || rethrow()
        return "$fallback (progress temporarily unavailable)"
    end
end

function poll_record(path;kwargs...)
    try
        return read_record(path;kwargs...)
    catch value
        transient_read_error(value) || rethrow()
        return nothing
    end
end

end
