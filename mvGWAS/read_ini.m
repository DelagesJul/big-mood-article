%{
READ_INI EXECUTION

read ini file and return value associated with given keys

Take Inputs : 
- .ini file path
- section name
- key name

Outputs:
- value as string

@author ulysse boureau, using chatGPT

%}
function value = read_ini(ini_file, section, key)
    % Convert the given key and section names
    section = strrep(section, '.', '_');
    key = strrep(key, '.', '_');

    % Parse .ini file into a structure
    ini_data = parse_ini(ini_file);

    % If the section or key doesn't exist, return an empty string
    if ~isfield(ini_data, section) || ~isfield(ini_data.(section), key)
        value = '';
        return;
    end

    % Fetch the value
    value = ini_data.(section).(key);

    % Look for %(key)s patterns and replace them with their respective values
    tokens = regexp(value, '%\((\w+)\)s', 'tokens');
    for i = 1:length(tokens)
        token = tokens{i}{1};
        % Convert token for dot handling
        token_field = strrep(token, '.', '_');
        if isfield(ini_data.(section), token_field)
            value = strrep(value, ['%(' token ')s'], ini_data.(section).(token_field));
        end
    end
end

function data = parse_ini(ini_file)
    fid = fopen(ini_file, 'r');
    if fid == -1
        error('Cannot open .ini file: %s', ini_file);
    end

    current_section = '';
    data = struct();

    while true
        line = fgetl(fid);
        if ~ischar(line)
            break; % EOF reached
        end

        % Remove leading and trailing white space
        line = strtrim(line);

        % Check if it's a section header
        if startsWith(line, '[') && endsWith(line, ']')
            current_section = line(2:end-1);
            current_section = strrep(current_section, '.', '_');
            data.(current_section) = struct();
        elseif ~isempty(current_section) && contains(line, '=')
            % Split the line into key-value pairs
            kv = split(line, '=');
            key = strtrim(kv{1});
            key = strrep(key, '.', '_');  % Convert dots to underscores
            value = strtrim(kv{2});
            data.(current_section).(key) = value;
        end
    end

    fclose(fid);
end