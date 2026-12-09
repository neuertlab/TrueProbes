function tf = isValidMatFile(fname)

tf = false;

if ~isfile(fname)
    return
end

d = dir(fname);

if isempty(d) || d.bytes == 0
    return
end

try
    info = whos('-file',fname);
    tf = true;
catch
    tf = false;
end

end