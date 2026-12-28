

cor.lw = function(x) cor(x,use="complete.obs")


setwd("C:\\Users\\ulric\\Dropbox\\Reanalysis of Published Studies\\big5.structure\\BFI44\\Oregon_SI\\")

library(foreign)

self = read.spss("SelfPeer_Self.sav",use.value.labels=FALSE)
self = data.frame(self)
colnames(self)

head(self$id)


out = self
table(complete.cases(out))
out[is.na(out)] = -99



write.table(out,"ESCS_self.dat",row.names=FALSE,col.names=FALSE)


peer = read.spss("SelfPeer_Peers.sav",use.value.labels=FALSE)
peer = data.frame(peer)
colnames(peer)

table(peer$id)

table(peer$relation)

peer = peer[peer$relation %in% c(2,3,6),]
table(peer$relation)

out = peer[,c(1,2,5,6,7:94)]
table(complete.cases(out))
out[is.na(out)] = -99

write.table(out,"ESCS_peer.dat",row.names=FALSE,col.names=FALSE)


p1 = peer[peer$relation == 2,]
p2 = peer[peer$relation == 3,]
p3 = peer[peer$relation == 6,]
dim(p3)


set.seed(123)

p1 <- p1[sample(nrow(p1)), ]
p1 <- p1[!duplicated(p1$id), ]

p2 <- p2[sample(nrow(p2)), ]
p2 <- p2[!duplicated(p2$id), ]

p3 <- p3[sample(nrow(p3)), ]
p3 <- p3[!duplicated(p3$id), ]

dim(self)
wide = merge(self,p1,by="id",all.x=TRUE)
dim(wide)
wide = merge(wide,p2,by="id",all.x=TRUE)
dim(wide)
wide = merge(wide,p3,by="id",all.x=TRUE)
dim(wide)

table(complete.cases(wide))


sapply(list(self = self, p1 = p1, p2 = p2, p3 = p3),
       function(x) sum(duplicated(x$id)))

i = 8
cor.lw(wide[,c(2+i,95+i,188+i,281+i)])

table(complete.cases(wide))

table(complete.cases(self))
table(complete.cases(p1))
table(complete.cases(p2))
table(complete.cases(p3))

colnames(p1)
colnames(p2)

dim(p1)
dim(p2)

colnames(wide)


p = data.frame(id = wide$id)

for (i in 1:88) {
  x = wide[, paste0("p", i, c(".x", ".y", ""))]
  x[x == -99] = NA

  p[[paste0("p", i)]] = rowMeans(x, na.rm = TRUE)
}

p[is.na(p)] = NA



dim(p)
colnames(p)
table(complete.cases(p))

si = merge(self,p,by="id",all.x=TRUE)
dim(si)
table(complete.cases(si))

out = si[complete.cases(si),]
dim(out)

out = wide
out[is.na(out)] = -99

out = si
out[is.na(out)] = -99

table(complete.cases(out))

colnames(out)

head(out)

gr <- sample(rep(1:2, length.out = nrow(out)))
table(gr)

dim(out)

out = cbind(gr,out)

write.table(out,"ESCS_self_avgP_N542.dat",row.names=FALSE,col.names=FALSE)

table(complete.cases(wide))

colnames(wide)

cor.lw(wide[,c(2,48)])
