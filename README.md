# Objectives of the simulator:
1. Create flight state data for Boeing 747 - 100 
2. Visulize the flight dynamics overtime

# Running the simulator
- flight_simulator.py contains the class flight_simulator
- Create an object of the class flight_simulator (next version wil include parsing the custom values)
- Use the method to start the simulation
```
simulate_flight_dynamics(flight_initial_state, t_span)
```

Here flight_initial_state is the 9*1 vector of 
state = [del_u, w, q, del_pitch, v, p, r, roll, yaw]
t_span contains the time data, to produce the sampling effect
- To store the data and to create plots use the methods
```
store_csv(dir_name, file_name)
plot(dir_name)
```
- To create the inputs, define a function and pass it as input while creating the flight simulator object.
For example to give elevator input of 2 second step input between at t+15 seconds define the following function 
```
def elevator_step(t):
    if t>15 and t<17:
        return 1
    else:
        return 0
```
```
flight_sim = flight_simulator(set_input_pitch = True, input_pitch = elevator_step)
```


