/^C/ { code = $2; keep = (code ~ /^(03010|00970|03008|03011|03009|03012|99974|03016)$/) }
keep && /^D/ { cat = (code == "00970") ? "path:sao00970" : "br:sao" code; print cat "\tsao:" $2 }
