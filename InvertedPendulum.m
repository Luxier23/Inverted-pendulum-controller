%% Modelado del pendulo invertido obtenido del libro de trabajo de Quanser
% Valores

Mc  = 0.7031;       %Kg         Masa del carro
Jp  = 1.2e-3;       %kg*m^2     Momento de inercia respecto del centro de gravedad del pendulo
Mp  = 0.127;        %Kg         Masa del pendulo
lp  = 0.1778;       %m          Distancia desde el pivote hasta el centro de gravedad del pendulo
Beq = 4.3;          %N*m*s      Coeficiente de amortiguamiento viscoso equivalente (carro + pendulo)
Bp  = 0.024;        %N*m*s/rad  Coeficiente de amortiguamineto viscoso del eje del pendulo
g   = 9.81;         %m/s^2      Constante de gravedad de la tierra

%% Espacio de Estados (Estados: x = [xc alpha xcp alphap]')
%  Por lo que x1 = xc, x2 = alpha, x3 = xcp y x4 = alphap

% Matriz A
A =        [0   0                           1                             0; ...
            0   0                           0                             1; ...
            0   (Mp^2)*(lp^2)*g/((Mp*lp^2 + Jp)*(Mc+Mp)-(Mp^2)*(lp^2))     -(Jp+Mp*(lp^2))*Beq/((Mp*lp^2 + Jp)*(Mc+Mp)-Mp^2*lp^2)     -Mp*lp*Bp/((Mp*lp^2 + Jp)*(Mc+Mp)-Mp^2*lp^2);...
            0   (Mp+Mc)*Mp*lp*g/((Mp*lp^2 + Jp)*(Mc+Mp)-Mp^2*lp^2)        -Mp*lp*Beq/((Mp*lp^2 + Jp)*(Mc+Mp)-Mp^2*lp^2)           -(Mp+Mc)*Bp/((Mp*lp^2 + Jp)*(Mc+Mp)-Mp^2*lp^2)]

% Matriz B
B =        [0   0   (Mp*lp^2 + Jp)/((Mp*lp^2 + Jp)*(Mc+Mp)-(Mp^2)*(lp^2))    Mp*lp/((Mp*lp^2 + Jp)*(Mc+Mp)-(Mp^2)*(lp^2))]'

% Matrices C y D
C = [1 0 0 0;0 1 0 0]
D = [0 0]'

% Convertimos el sistema a espacio de estados
PENDULUM_SS = ss(A,B,C,D);

%% Obtener controlador
% Verificamos sus valores propios
P = eig(PENDULUM_SS)

% Declaramos los polos deseados
Pd = [-12+4.5i -12-4.5i -2 -3]';

% Calculamos el vector de ganancias para dichos polos
K = acker(A,B,Pd)

% Ganancia del observador
Ke = place(A',C',Pd*5)'

%% sistema en lazo cerrado

% Calculamos A y B nuevas para lazo cerado
A_bar = A-B*K;
B_bar = B*K(1);

% Convertimos nuestro sistema a espacio de estados ya con la ganancia incluida
sys_lc = ss(A_bar,B_bar,C,D)

% Se grafica el sistema con valores iniciales de 1 en todas las variables de estado
initial(sys_lc, [1 1 1 1])

% Verificamos los valores propios de nuestro sistema con controlador
Plc = eig(sys_lc)