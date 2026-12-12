function expect_error(fn, id)
%EXPECT_ERROR Checks that FN() fails with the error identifier ID.
%   Used by test_cl1norm_mex.m and test_cl1norm_linf.m. A file of its own
%   and not a local function of the test scripts: Octave only knows a
%   function in a script after its definition, MATLAB wants it at the end.
    try
        out = fn(); %#ok<NASGU> one output, the mex gateway requires it
    catch err
        assert(strcmp(err.identifier, id), ...
               'expected error %s, got %s', id, err.identifier);
        return;
    end
    error('test:noError', 'expected error %s, got none', id);
end
