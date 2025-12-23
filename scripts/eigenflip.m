%% standardize the data
%% eigenflip - Standardize all e1U components as negative, all e2V components as postive

function table=eigenflip(table)
    for i=1:height(table)
        if table.e1U(i)>0
            table.e1U(i)=table.e1U(i)*-1;
            table.e1V(i)=table.e1V(i)*-1;
        end
        if table.e2V(i)<0
            table.e2U(i)=table.e2U(i)*-1;
            table.e2V(i)=table.e2V(i)*-1;
        end
    end
end