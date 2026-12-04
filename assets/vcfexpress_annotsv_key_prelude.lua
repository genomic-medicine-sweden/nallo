-- Reserve a temporary VCF INFO tag and assign a unique key to each record
-- so AnnotSV rows can be matched back to their original VCF records.
local key = "NALLO_ANNOTSV_KEY"
local declared = pcall(function() return header:info_get(key) end)
if declared then
    error("Input VCF already declares the reserved INFO tag " .. key)
end
header:add_info({ID=key, Number="1", Type="String", Description="\"Temporary AnnotSV record key\""})

local record_number = 0
function next_record_key()
    record_number = record_number + 1
    return tostring(record_number)
end
