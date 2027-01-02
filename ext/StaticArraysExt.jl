module StaticArraysExt
import DSP
import StaticArrays

DSP.conv_axis_with_offset(::StaticArrays.SOneTo) = false
DSP.conv_output_axis_onebased(::StaticArrays.SOneTo{M}, ::StaticArrays.SOneTo{N}) where {M,N} =
    StaticArrays.SOneTo{max(0, M + N - 1)}()

end
