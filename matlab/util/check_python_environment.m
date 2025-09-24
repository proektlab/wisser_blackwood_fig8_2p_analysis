function env = check_python_environment(test_command, python_path)

arguments
    test_command (1,:) char = ''  % Python command to test
    python_path (1,:) char = ''  % Path to python passed explicitly
end

% If a python environment is not loaded, attempts to initialize it with the camian environment
curr_pyenv = pyenv;
if curr_pyenv.Status ~= "Loaded"
    if ~isempty(python_path)
        fprintf('Initializing python environment from %s\n', python_path);
        env = pyenv('Version', python_path);
    else
        % python might still be usable, but we don't know the path
        warning('Python must be initialized to load data from caiman');
        env = curr_pyenv;
    end
else
    env = curr_pyenv;
end

if ~isempty(test_command)
    try pyrun(test_command)
    catch me
        if isa(me, 'matlab.exception.PyException')
            new_err = MException('EthanCode:badPythonEnv', ...
                'Could not run command "%s" in current python environment', test_command);
            new_err = addCause(new_err, me);
            throw(new_err);
        else
            rethrow(me);
        end
    end        
end

end

