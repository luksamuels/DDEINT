import math


# This function computes the mathematical result to the DDE of the form:
# y'(y, t) = -y(t-tau)
def func(t, tau):
    n = math.floor(t / tau) + 1
    ret = 1
    for k in range(1, n+1):
        sign = math.pow(-1, k)
        numer = pow(t - ((k -1)*tau), k)
        denom = math.factorial(k)
        ret += sign * (numer / denom)
    return ret

def compare_function(time_array, calculated_values, tau, function_string):
    print("------------------------------------------")
    print("TESTING function")
    print("    ", function_string)
    print(f"From time [{time_array[0]}, {time_array[-1]}]")

    cumulative_error = 0.0
    for time, value in zip(time_array, calculated_values):
        true_value = func(time, tau)
        step_error = abs(value - true_value) - cumulative_error
        cumulative_error += step_error
        print(f"t: {time}, y(t): {value}, yT(t): {true_value}, error_stp: {step_error}, error_cm: {cumulative_error}")

def main():
    # values must be hard-coded for now
    time_values = [0, 0.005, 0.055, 0.491572, 0.928144, 1.48302, 1.98169, 2.48036, 3.20183, 4.14411, 5.1073, 6.49369, 7.94559, 9.4993, 10]
    function1 = []
    function1_string = "y'(t) = -y(t-0.5)"
    compare_function(time_values, function1, 0.5, function1_string)
    function2 = []
    function2_string = "y'(t) = -y(t-1.0)"
    compare_function(time_values, function2, 1.0, function2_string)
    function3 = []
    function3_string = "y'(t) = -y(t-1.5)"
    compare_function(time_values, function3, 1.5, function3_string)
    function4 = []
    function4_string = "y'(t) = -y(t-2.0)"
    compare_function(time_values, function4, 2.0, function4_string)

    for time in time_values:
        print(f"[{time}, {func(time, 0.5)}, {func(time, 1.0)},{func(time, 1.5)},{func(time, 2.0)}]")

if __name__ == "__main__":
    main()

"""
t: {time} y(t): {calculated} yT(t): {true value} error_stp: {error from step} error_cm: {cumulative_error}

input: zip(time, calculated value)







"""