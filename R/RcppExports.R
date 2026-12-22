joint_test1 <- function(Yhat, Z, MG, B, C, V) {
    .Call(`_EpiJAG_joint_test1`, Yhat, Z, MG, B, C, V)
}
