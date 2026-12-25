PROGRAM RandomExample
    double precision :: random_num(3)
    random_num(1:3) = 0.0d0
    call random_seed()
    call random_number(random_num(2))
    PRINT *, "Random number: ", random_num
END PROGRAM RandomExample
