# Create a Windows job limiting private committed memory and terminating all owned descendants on close.
function memory_job(limit_mib)
    Sys.iswindows() && Sys.WORD_SIZE==64 || error("Resource protection requires 64-bit Windows")
    handle=ccall((:CreateJobObjectW,"kernel32"),Ptr{Cvoid},(Ptr{Cvoid},Ptr{UInt16}),C_NULL,C_NULL)
    handle==C_NULL && error("Cannot create worker job")
    buffer=zeros(UInt8,144)
    try
        GC.@preserve buffer begin
            unsafe_store!(Ptr{UInt32}(pointer(buffer,17)),UInt32(0x2000|0x200|0x20))
            unsafe_store!(Ptr{UInt32}(pointer(buffer,57)),UInt32(0x4000))
            unsafe_store!(Ptr{UInt64}(pointer(buffer,121)),UInt64(limit_mib)*2^20)
            ccall((:SetInformationJobObject,"kernel32"),Int32,(Ptr{Cvoid},Int32,Ptr{UInt8},UInt32),
                handle,Int32(9),pointer(buffer),UInt32(144))!=0 || error("Cannot set worker job memory limit")
        end
        return handle
    catch
        close_memory_job(handle)
        rethrow()
    end
end

# Attach only the just-launched process to its supervisor's memory job.
function attach_memory_job(handle,pid)
    process=ccall((:OpenProcess,"kernel32"),Ptr{Cvoid},(UInt32,Int32,UInt32),UInt32(0x501),Int32(0),UInt32(pid))
    process==C_NULL && error("Cannot open worker for resource protection")
    try
        ccall((:AssignProcessToJobObject,"kernel32"),Int32,(Ptr{Cvoid},Ptr{Cvoid}),handle,process)!=0 ||
            error("Cannot attach worker to memory job")
    finally
        ccall((:CloseHandle,"kernel32"),Int32,(Ptr{Cvoid},),process)
    end
end

# Terminate the owned job using its retained handle rather than reopening a process.
function terminate_memory_job(handle)
    ok=ccall((:TerminateJobObject,"kernel32"),Int32,(Ptr{Cvoid},UInt32),handle,UInt32(137))
    if ok==0
        code=ccall((:GetLastError,"kernel32"),UInt32,())
        error("Cannot terminate worker job: Windows error $code")
    end
    return nothing
end

# Close the job handle and stop any surviving descendants belonging to it.
function close_memory_job(handle)
    handle==C_NULL || ccall((:CloseHandle,"kernel32"),Int32,(Ptr{Cvoid},),handle)!=0 || error("Cannot close worker job")
    return nothing
end
