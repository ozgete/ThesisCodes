function value = get_option(options, field_name, default_value)
%GET_OPTION Read a field from an options structure with a default.

    if isfield(options, field_name)
        value = options.(field_name);
    else
        value = default_value;
    end
end
