function testParameterValidation()
% A backup clearance larger than the air gap is rejected with a message naming the parameter.
p = amb.defaultParameters();
p.backup.clearance_m = 2 * p.bearing.airGap_m;
try
    amb.validateParameters(p);
    error('test:noError', 'validation accepted a backup clearance larger than the air gap');
catch caught
    assert(strcmp(caught.identifier, 'amb:invalidParameter'), 'wrong error: %s', caught.message);
    assert(~isempty(strfind(caught.message, 'backup.clearance_m')), 'message does not name the parameter');
end
end
