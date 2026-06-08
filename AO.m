function [A]=AO(TETA)

A= [TETA(1)        0       TETA(3)      0      ;
        0       TETA(2)    0          TETA(4)  ;
    TETA(2)   TETA(1)   TETA(4)   TETA(3) ];
end