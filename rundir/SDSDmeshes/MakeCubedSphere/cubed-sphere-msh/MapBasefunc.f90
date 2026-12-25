SUBROUTINE MapBaseFunc(func, xi, eta, beta)
    IMPLICIT NONE
    DOUBLE PRECISION :: func(8), xi, eta, beta
    func(1) = (1 - xi)*(1 - eta)*(1 - beta)
    func(2) = (1 - eta)*xi*(1 - beta)
    func(3) = xi*eta*(1 - beta)
    func(4) = (1 - xi)*eta*(1 - beta)
    func(5) = (1 - xi)*(1 - eta)*beta
    func(6) = xi*(1 - eta)*beta
    func(7) = xi*eta*beta
    func(8) = (1 - xi)*eta*beta
    return
END SUBROUTINE MapBaseFunc

SUBROUTINE MapBaseFunc20(func, xi, eta, beta)
    IMPLICIT NONE
    DOUBLE PRECISION:: func(20), xi, eta, beta
    func(1) = (1 - xi)*(1 - eta)*(1 - beta)*(-2*xi - 2*eta - 2*beta + 1)
    func(4) = (1 - xi)*eta*(1 - beta)*(-2*xi + 2*eta - 2*beta - 1)
    func(8) = (1 - xi)*eta*beta*(-2*xi + 2*eta + 2*beta - 3)
    func(5) = (1 - xi)*(1 - eta)*beta*(-2*xi - 2*eta + 2*beta - 1)
    func(2) = xi*(1 - eta)*(1 - beta)*(2*xi - 2*eta - 2*beta - 1)
    func(3) = xi*eta*(1 - beta)*(2*xi + 2*eta - 2*beta - 3)
    func(7) = xi*eta*beta*(2*xi + 2*eta + 2*beta - 5)
    func(6) = xi*(1 - eta)*beta*(2*xi - 2*eta + 2*beta - 3)

    func(9) = 4*xi*(1 - xi)*(1 - eta)*(1 - beta)
    func(11) = 4*xi*(1 - xi)*eta*(1 - beta)
    func(15) = 4*xi*(1 - xi)*eta*beta
    func(13) = 4*xi*(1 - xi)*(1 - eta)*beta
    func(12) = 4*(1 - xi)*eta*(1 - eta)*(1 - beta)
    func(16) = 4*(1 - xi)*eta*(1 - eta)*beta
    func(14) = 4*xi*eta*(1 - eta)*beta
    func(10) = 4*xi*eta*(1 - eta)*(1 - beta)

    func(18) = 4*(1 - xi)*(1 - eta)*beta*(1 - beta)
    func(17) = 4*xi*(1 - eta)*beta*(1 - beta)
    func(19) = 4*xi*eta*beta*(1 - beta)
    func(20) = 4*(1 - xi)*eta*beta*(1 - beta)
    return
END SUBROUTINE MapBaseFunc20

SUBROUTINE xyCoor_atGps(ns, xxs, xi, eta, beta, xx)
    IMPLICIT NONE
    INTEGER, INTENT(IN)::ns
    INTEGER:: i, nb
    DOUBLE PRECISION:: xxs(3, ns), xx(3), xi, eta, beta
    DOUBLE PRECISION, pointer, dimension(:)::func
    allocate (func(ns))
    if (ns == 8) call MapBaseFunc(func, xi, eta, beta)
    if (ns == 20) call MapBaseFunc20(func, xi, eta, beta)
    do i = 1, 3
        xx(i) = 0.0d0
        do nb = 1, ns
            xx(i) = xx(i) + xxs(i, nb)*func(nb)
        end do
    end do
    deallocate (func)
    return
END SUBROUTINE xyCoor_atGps
